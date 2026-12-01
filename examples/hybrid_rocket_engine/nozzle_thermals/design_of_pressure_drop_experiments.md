# Parameter Sweeps
- Helix pitch determined by different combinations of:
    - parallel_width_between_channel_walls: 0.5-5.0 mm
    - number of channels: 1-30 (probably 1-10 for ethanol)




# Fittings
## General PID layout:
pump → tee ─→ bypass needle valve → drain     (sets how much flow goes to the test section)
          └─→ gauge → test channel → gauge → back-pressure needle valve → bucket/flowmeter

## Fitting Types Used:
- -4 SAE O-ring Boss
    - 1/4" tube OD to -4 ORB fitting:
        - https://www.mcmaster.com/52245K264/ (33$ each)
        - nothing found on aliexpress, we're going to do MCMaster for this one
    
- Valves (these aren't backpressure valves, but they might be good enough)
    - https://www.amazon.ca/TAISHER-Stainless-Steel-Compression-Valve/dp/B0GS4MNN9N/ref=sr_1_1?crid=1VVD7Z1BZFWKX&dib=eyJ2IjoiMSJ9.vBt_dIzckVcWV2jUl8B-R_y7FSpnA7z8I0sNunkU8p_IWBEVSmZDMy5e1YAFWH6tadpxqHx1ZPFDdSeL6bBa4Lxf6VsG_B9APzIvdUuIYG0-MZGKi0jAYztm8az7MnhJkfDHy15PEH9ZQ7MzVUnxIq3GKlZ57aEdIwEYqEuUozW0XD0nnvdBd1Y6rItT47Mw4en0JM9n2vnPje9OyGPf96Y2gG3853bbjjj0ReXs1O-fg7eN8knvD0G1jD8k36aq5t33fE9DoXerwkshpqUAxl6hSZe6xR_4J0AyeCyAIkg.5YZSoGOjJaYzUqdsnSbi1loaxMuNOIBWLVUMVXhzNLY&dib_tag=se&keywords=valve&qid=1796150485&sprefix=val%2Cspecialty-aps%2C174&sr=8-1&srs=37042031011&th=1
    - https://www.amazon.ca/TAISHER-Stainless-Compression-Degree-Control/dp/B0CLXHZZCW/ref=asc_df_B0D2PZQSC6?mcid=8c3b8a68ae4935c3ac96558a66d86c28&tag=googleshopc0c-20&linkCode=df0&hvadid=706827341414&hvpos=&hvnetw=g&hvrand=13112542745855300252&hvpone=&hvptwo=&hvqmt=&hvdev=c&hvdvcmdl=&hvlocint=&hvlocphy=9001271&hvtargid=pla-2386186014707&hvcampaign=21504451831&hvocijid=13112542745855300252-B0D2PZQSC6-&hvexpln=0&gad_source=1&th=1 
    - Hmm, these actually seem like they're avaliable on aliexpress, you should probably check there
    - For example:
    - https://www.aliexpress.com/item/1005008613097798.html?spm=a2g0o.productlist.main.3.255033afxgG8iJ&algo_pvid=bb341c0b-50dc-406e-8971-69bec36fd5a0&algo_exp_id=bb341c0b-50dc-406e-8971-69bec36fd5a0-2&pdp_ext_f=%7B"order"%3A"29"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2115.21%217.60%21%21%2110.41%215.20%21%402101e75417961507230514121e1096%2112000045950540688%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=OPcEsNbTc3So&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005008613097798%7C_p_origin_prod%3A
        - Rated for 6.8 MPa

Check this one company, they always have great offerings on amazon:
- https://www.amazon.ca/s?srs=37042031011&rh=p_89%3ATAISHER 