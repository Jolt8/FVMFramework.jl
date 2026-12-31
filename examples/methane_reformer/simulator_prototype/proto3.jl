include("setup_design.jl")
const SCRATCH = (:reformer_density,:reformer_cp,:reformer_viscosity,:reformer_k,:reformer_prandtl,
    :syngas_return_density,:syngas_return_cp,:syngas_return_viscosity,:syngas_return_k,:syngas_return_prandtl,:syngas_return_Re,
    :flue_gas_density,:flue_gas_cp,:flue_gas_viscosity,:flue_gas_k,:flue_gas_prandtl,:flue_gas_Re)
@eval mutable struct Scratch{T}
    $([:($s::T) for s in SCRATCH]...)
end
Scratch{T}() where T = Scratch{T}(ntuple(_->T(NaN),length(SCRATCH))...)
struct PView{T,P}; p::P; s::Scratch{T}; end
@inline Base.getproperty(v::PView,n::Symbol) = n in SCRATCH ? getfield(getfield(v,:s),n) : getproperty(getfield(v,:p),n)
@inline Base.setproperty!(v::PView,n::Symbol,x) = setfield!(getfield(v,:s),n,x)
mutable struct Bed{T}; length::Float64; temperature::T; effective_radial_conductivity::T; wall_coefficient_without_radiation::T; end
struct Dist; length::Float64; distance_from_inlet::Float64; end

struct Par{P,S,Y,F}
    p::P; sys::S; Y0::Y; Yf::F
    N::Int; Ns::Int; nr::Int
    L::Vector{Float64}; syn::Vector{Dist}; flue::Vector{Dist}
    Cbed::Float64; Ctube::Float64; Cpipe::Float64; Csleeve::Float64; Cins::Vector{Float64}; Gins::Vector{Float64}
    legacy::Bool; axial::Float64; Tf_in::Float64; Aax::NTuple{3,Float64}
end

# ASSUMED heat capacities: not in the user's model
const CP_STEEL=600.0; const CP_CAT=900.0; const RHO_INS=510.0; const CP_INS=1050.0

function make_par(; n=100, nr=4, legacy=true, axial=0.0)
    sys=make_system(n); p=make_p(); st,_=size_reformer!(p,sys); simple_catalyst_effectiveness!(p,sys)
    Yf=combustion_product_mass_fractions(p)
    hr=combustion_gas_enthalpy(combustion_reactant_mass_fractions(p),p.combustor_inlet_temperature)
    loss=p.combustor_heat_loss_fraction*p.fuel_mass_flow/COMBUSTION_SPECIES_DATA.methane.molecular_weight*p.methane_combustion_lhv
    Tf=combustion_gas_temperature(Yf,hr-loss/p.combustor_mass_flow;temperature_guess=2000.0); p.combustor_outlet_temperature=Tf
    ring(ri,t)=pi*((ri+t)^2-ri^2)
    At=ring(p.reformer_pipe_inner_radius,p.reformer_flue_gas_wall_thickness); Ap=ring(p.syngas_return_pipe_inner_radius,p.syngas_return_wall_thickness); As=ring(p.sleeve_inner_radius,p.sleeve_wall_thickness)
    Cb=p.reformer_section_area*p.catalyst_particle_density*(1-p.bed_void_fraction)*CP_CAT
    e=collect(range(p.insulation_inner_radius,p.insulation_outer_radius,length=nr+1)); c=[sqrt(e[k]*e[k+1]) for k in 1:nr]
    Cins=[pi*(e[k+1]^2-e[k]^2)*RHO_INS*CP_INS for k in 1:nr]
    k=p.insulation_conductivity; nodes=[e[1];c]; hl=p.heat_loss_uncertainty
    G=[hl*2pi*k/log(nodes[j+1]/nodes[j]) for j in 1:nr]; push!(G,hl*2pi/(log(e[end]/c[end])/k+1/(p.outside_heat_transfer_coefficient*e[end])))
    Par(p,sys,ReformingMassFractions(values(reforming_inlet_mass_fractions(p))),Yf,length(st.reformer),length(st.syngas_return),nr,
        [s.length for s in st.reformer],[Dist(s.length,s.distance_from_inlet) for s in st.syngas_return],[Dist(s.length,s.distance_from_inlet) for s in st.flue_gas],
        Cb,p.wall_density*At*CP_STEEL,p.wall_density*Ap*CP_STEEL,p.wall_density*As*CP_STEEL,Cins,G,legacy,axial,Tf,(At,Ap,As)), st
end
nstates(q)=q.N*(3+q.nr)+q.Ns
# layout: bed[N] tube[N] sleeve[N] pipe[Ns] ins[nr,N]
# steps 1-4: gas marches and every film/wall heat flow, in W per cell
function gas_side_heat!(du,u,q::Par)
    T=eltype(u); p=q.p; N,Ns,nr=q.N,q.Ns,q.nr
    v=PView{T,typeof(p)}(p,Scratch{T}()); b=Bed{T}(0.0,T(NaN),T(NaN),T(NaN)); sys=q.sys
    Tb=view(u,1:N);Tt=view(u,N+1:2N);Tsl=view(u,2N+1:3N);Tp=view(u,3N+1:3N+Ns);Ti=reshape(view(u,3N+Ns+1:3N+Ns+nr*N),nr,N)
    dTb=view(du,1:N);dTt=view(du,N+1:2N);dTsl=view(du,2N+1:3N);dTp=view(du,3N+1:3N+Ns);dTi=reshape(view(du,3N+Ns+1:3N+Ns+nr*N),nr,N)
    fill!(du,zero(T)); m=p.reformer_mass_flow; mf=p.combustor_mass_flow
    r1,r2,r3,r4,r5=p.syngas_return_pipe_inner_radius,p.syngas_return_pipe_outer_radius,p.reformer_pipe_inner_radius,p.reformer_pipe_outer_radius,p.sleeve_inner_radius
    # 1. bed gas, downwards: gas and pellets share one temperature
    Tin=T(p.reformer_inlet_temperature); P=T(p.reformer_inlet_pressure); Y=map(T,q.Y0); h=reforming_gas_enthalpy(Y,Tin)
    keff=Vector{T}(undef,N);hw=Vector{T}(undef,N)
    for i in 1:N
        b.length=q.L[i]; Tq = q.legacy ? Tin : Tb[i]; b.temperature=Tq
        update_reformer_properties!(v,sys,Tq,P,Y); update_bed_heat_transfer!(v,sys,b,Tq); keff[i]=b.effective_radial_conductivity;hw[i]=b.wall_coefficient_without_radiation
        dP=reformer_station_pressure_drop(v,sys,b)
        rho=reforming_gas_density(Y,Tb[i],P); dt=reforming_gas_residence_time(q.L[i],p.reformer_section_area,m,rho,p.bed_void_fraction)
        Y=reforming_reaction_step(Y,Tb[i],P,dt,p)
        hout=reforming_gas_enthalpy(Y,Tb[i]); dTb[i]+=m*(h-hout); h=hout; P-=dP; Tin=Tb[i]
    end
    # 2. tube wall -> bed
    for i in 1:N
        Tq = q.legacy ? (i==1 ? T(p.reformer_inlet_temperature) : Tb[i-1]) : Tb[i]
        b.length=q.L[i];b.temperature=Tq;b.effective_radial_conductivity=keff[i];b.wall_coefficient_without_radiation=hw[i]
        Ti3=Tt[i]; Q=zero(T)
        for _ in 1:6
            Rw=log(r4/r3)/(2pi*wall_conductivity(p,(Ti3+Tt[i])/2)); Q=(Tt[i]-Tq)/(Rw+1/(2pi*r3*bed_side_coefficient(p,sys,b,Ti3,:outer))); Ti3=Tt[i]-Q*Rw
        end
        dTb[i]+=Q*q.L[i]; dTt[i]-=Q*q.L[i]
    end
    # 3. syngas, upwards
    Ts=Tb[N]; hs=h; Ps=P-grate_pressure_drop(p,sys,Ts,P,Y)
    for i in Ns:-1:1
        Tq = q.legacy ? (i==1 ? T(p.reformer_inlet_temperature) : Tb[i-1]) : Tb[i]
        b.temperature=Tq;b.effective_radial_conductivity=keff[i];b.wall_coefficient_without_radiation=hw[i]
        Ta=(Ts+Tq)/2; hc=syngas_return_heat_transfer_coefficient(v,sys,q.syn[i],Ts,Ps,Y,Ta)
        Rw=log(r2/r1)/wall_conductivity(p,Ta); G1=2pi/(1/(hc*r1)+Rw/2)*q.L[i]; G2=2pi/(Rw/2+1/(bed_side_coefficient(p,sys,b,Ta,:inner)*r2))*q.L[i]
        if q.legacy; Qs=G1*(Ts-Tp[i]); hs-=Qs/m; Tn=reforming_gas_temperature(Y,hs;temperature_guess=Ts)
        else; Tn=Tp[i]+(Ts-Tp[i])*exp(-G1/(m*v.syngas_return_cp)); hn=reforming_gas_enthalpy(Y,Tn); Qs=m*(hs-hn); hs=hn; end
        Qb=G2*(Tp[i]-Tq); dTp[i]+=Qs-Qb; dTb[i]+=Qb; Ps-=syngas_return_pressure_drop(v,sys,q.syn[i]); Ts=Tn
    end
    # 4. flue gas, upwards
    Tf=T(q.Tf_in); hf=combustion_gas_enthalpy(q.Yf,Tf); X=combustion_gas_mole_fractions(q.Yf); Pr=(X.water+X.carbon_dioxide)*p.ambient_pressure
    for i in N:-1:1
        update_flue_gas_properties!(v,sys,Tf,q.Yf); hc=flue_gas_convection_coefficient(v,sys,q.flue[i]); L=q.L[i]
        Gs=2pi*r5*(hc+gas_radiation_coefficient(p,Tf,Tsl[i],Pr,2p.flue_gas_annulus_gap))*L; Gt=2pi*r4*(hc+gas_radiation_coefficient(p,Tf,Tt[i],Pr,2p.flue_gas_annulus_gap))*L
        Gr=2pi*r4*STEFAN_BOLTZMANN*(Tsl[i]^2+Tt[i]^2)*(Tsl[i]+Tt[i])/(1/p.wall_emissivity+r4/r5*(1/p.wall_emissivity-1))*L
        if q.legacy; Qs=Gs*(Tf-Tsl[i]);Qt=Gt*(Tf-Tt[i]); hf-=(Qs+Qt)/mf; Tn=combustion_gas_temperature(q.Yf,hf;temperature_guess=Tf)
        else; Te=(Gs*Tsl[i]+Gt*Tt[i])/(Gs+Gt); Tn=Te+(Tf-Te)*exp(-(Gs+Gt)/(mf*v.flue_gas_cp)); hn=combustion_gas_enthalpy(q.Yf,Tn); Qtot=mf*(hf-hn); hf=hn
            Tm=Te+Qtot/(Gs+Gt); Qs=Gs*(Tm-Tsl[i]);Qt=Gt*(Tm-Tt[i]); end
        Qr=Gr*(Tsl[i]-Tt[i]); dTt[i]+=Qt+Qr; dTsl[i]+=Qs-Qr; Tf=Tn
    end
    nothing
end
function rhs!(du,u,q::Par,t)
    gas_side_heat!(du,u,q); p=q.p; N,Ns,nr=q.N,q.Ns,q.nr
    Tb=view(u,1:N);Tt=view(u,N+1:2N);Tsl=view(u,2N+1:3N);Tp=view(u,3N+1:3N+Ns);Ti=reshape(view(u,3N+Ns+1:3N+Ns+nr*N),nr,N)
    dTb=view(du,1:N);dTt=view(du,N+1:2N);dTsl=view(du,2N+1:3N);dTp=view(du,3N+1:3N+Ns);dTi=reshape(view(du,3N+Ns+1:3N+Ns+nr*N),nr,N)
    # 5. insulation, radial
    for i in 1:N
        up=Tsl[i]
        for k in 1:nr; Q=q.Gins[k]*q.L[i]*(up-Ti[k,i]); k==1 ? (dTsl[i]-=Q) : (dTi[k-1,i]-=Q); dTi[k,i]+=Q; up=Ti[k,i]; end
        dTi[nr,i]-=q.Gins[nr+1]*q.L[i]*(up-p.ambient_temperature)
    end
    # 6. axial conduction along the steel (0 for the steady-state comparison)
    if q.axial>0
        for (T_,dT_,A,n) in ((Tt,dTt,q.Aax[1],N),(Tp,dTp,q.Aax[2],Ns),(Tsl,dTsl,q.Aax[3],N)), i in 1:n-1
            Q=q.axial*wall_conductivity(p,(T_[i]+T_[i+1])/2)*A*(T_[i]-T_[i+1])/((q.L[i]+q.L[i+1])/2); dT_[i]-=Q; dT_[i+1]+=Q
        end
    end
    for i in 1:N; dTb[i]/=q.Cbed*q.L[i]; dTt[i]/=q.Ctube*q.L[i]; dTsl[i]/=q.Csleeve*q.L[i]; for k in 1:nr; dTi[k,i]/=q.Cins[k]*q.L[i]; end; end
    for i in 1:Ns; dTp[i]/=q.Cpipe*q.L[i]; end
    nothing
end
# Steady solution of the user's model mapped onto the ODE states
function steady_state(q)
    d=run_design(make_p(),q.sys); s=d.stations; N,Ns,nr=q.N,q.Ns,q.nr; p=d.p; u=zeros(nstates(q))
    Tin=[x.temperature for x in s.reformer]; u[1:N].=[Tin[2:end];d.solution.bed_outlet.temperature]
    u[N+1:2N].=[x.tube_outer_wall_temperature for x in s.reformer]; u[2N+1:3N].=[x.sleeve_temperature for x in s.flue_gas]
    for i in 1:Ns; Rw=log(p.syngas_return_pipe_outer_radius/p.syngas_return_pipe_inner_radius)/wall_conductivity(p,(s.syngas_return[i].temperature+Tin[i])/2)
        u[3N+i]=s.syngas_return[i].wall_temperature-s.reformer[i].heat_from_syngas/s.reformer[i].length/(2pi)*Rw/2; end
    for i in 1:N; R=cumsum(1 ./q.Gins); f=(u[2N+i]-p.ambient_temperature)/R[end]; for k in 1:nr; u[3N+Ns+(i-1)*nr+k]=u[2N+i]-f*R[k]; end; end
    u,d
end
