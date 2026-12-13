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

- -2 SAE O-ring Boss to some kind of fitting (likely 1/4" NPT)
    - https://greggdistributors.ca/hose-and-fittings/Hydraulic-Fittings/Hydraulic-Adapters/steel-hydraulic-hose-adapters/bre64050202o?srcid=search 
    - search up item code: 6405-02-02
    - Had notebookLM find some options: https://notebook.google.com/notebook/4462e421-f1b0-467f-a87f-788461180dca 
    - (-2 ORB to 1/4" male npt) (best option by far) https://www.hpcouplers.com/collections/foster-orb-stainless-fittings/products/foster-fss316-6401-02-04 
    - Don't do Titan Fittings or Hydraulic Direct, shipping is 40$

- 1/4" female NPT to 1/4" compression tube fitting
    - https://www.aliexpress.com/item/1005003278703328.html?spm=a2g0o.productlist.main.1.5fbe9047pX1tcc&algo_pvid=3547a6b9-0583-47b5-9bda-fff3065b6f20&algo_exp_id=3547a6b9-0583-47b5-9bda-fff3065b6f20-0&pdp_ext_f=%7B"order"%3A"167"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2114.40%2110.08%21%21%219.86%216.90%21%40210328df17962367056583384e0cf9%2112000036853952064%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=3dCNUzg6MXsC&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005003278703328%7C_p_origin_prod%3A 
    
- Valves (these aren't backpressure valves, but they might be good enough)
    - (1/4" compression tube x 1/4" compression tube) needle valve (8$ CAD):
        - https://www.aliexpress.com/item/1005008613097798.html?spm=a2g0o.productlist.main.3.255033afxgG8iJ&algo_pvid=bb341c0b-50dc-406e-8971-69bec36fd5a0&algo_exp_id=bb341c0b-50dc-406e-8971-69bec36fd5a0-2&pdp_ext_f=%7B"order"%3A"29"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2115.21%217.60%21%21%2110.41%215.20%21%402101e75417961507230514121e1096%2112000045950540688%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=OPcEsNbTc3So&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005008613097798%7C_p_origin_prod%3A

- Instrumentation Tees
    - (1/4" compression tube x 1/4" compression tube x M20 female thread 16$) 
        - https://www.aliexpress.com/item/1005009037956965.html?spm=a2g0o.productlist.main.26.6ca9iPj2iPj2Vs&algo_pvid=07752808-a413-438a-b6ea-5d85b43b9bad&algo_exp_id=07752808-a413-438a-b6ea-5d85b43b9bad-25&pdp_ext_f=%7B%22order%22%3A%2212%22%2C%22eval%22%3A%221%22%2C%22fromPage%22%3A%22search%22%7D&pdp_npi=6%40dis%21CAD%2116.94%2113.38%21%21%2177.14%2160.93%21%402101c28d17961523097227037e0fb0%2112000047671812333%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3A7012a332%3Bm03_new_user%3A-29895&curPageLogUid=RhUPqvduU46o&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005009037956965%7C_p_origin_prod%3A

- male m22 14mm to 1/4" male NPT fitting (paris with 1/4" female NPT to compression tube fitting)
    - https://www.amazon.ca/Fitvell-Pressure-Fitting-M22-14mm-4500PSI/dp/B0C6TGJBKK/ref=asc_df_B0C6TGJBKK?mcid=87b50644de7737afaccad74f39473e99&tag=googleshopc0c-20&linkCode=df0&hvadid=706745350945&hvpos=&hvnetw=g&hvrand=14556286114677235143&hvpone=&hvptwo=&hvqmt=&hvdev=c&hvdvcmdl=&hvlocint=&hvlocphy=9001271&hvtargid=pla-2246326587975&hvcampaign=21494172420&psc=1&hvocijid=14556286114677235143-B0C6TGJBKK-&hvexpln=0&gad_source=1 
    - Don't bother looking on aliexpress for this

- any female or male combination of 1/4" NPT tee 
    - https://www.aliexpress.com/item/1005002339933101.html?spm=a2g0o.productlist.main.8.548f75fd64pmK7&algo_pvid=dfab5ba0-b373-4afc-8049-6630de8e9166&algo_exp_id=dfab5ba0-b373-4afc-8049-6630de8e9166-7&pdp_ext_f=%7B"order"%3A"381"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%217.18%216.89%21%21%214.92%214.72%21%40210328c017962652263991050e10b1%2112000020174979896%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=xuFYGy7OggeO&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005002339933101%7C_p_origin_prod%3A 

- 1/4" npt female-female valve (includes orifice size and cv!) 
    - 36 CAD
    - 6000 psi max pressure
    - https://www.aliexpress.com/item/1005007810727737.html?spm=a2g0o.productlist.main.3.339b4613vpo7eW&algo_pvid=c6a5d468-303d-4c5a-9b81-1c6bea0a33f8&algo_exp_id=c6a5d468-303d-4c5a-9b81-1c6bea0a33f8-2&pdp_ext_f=%7B"order"%3A"310"%2C"spu_best_type"%3A"price"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2120.38%2120.38%21%21%2193.02%2193.02%21%4021032c8d17962655685763097e0d06%2112000050787142810%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=x48Bp17TFvE6&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005007810727737%7C_p_origin_prod%3A 

- 1/4" npt any combination of female or male valve
    - 10 CAD
    - 160 bar max pressure
    - https://www.aliexpress.com/item/32998504167.html?spm=a2g0o.productlist.main.1.25d530d5uI5diT&algo_pvid=3f233c73-bb1d-4705-b630-62a80dae7944&algo_exp_id=3f233c73-bb1d-4705-b630-62a80dae7944-0&pdp_ext_f=%7B"order"%3A"572"%2C"spu_best_type"%3A"price"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2121.90%2110.86%21%21%2199.97%2149.58%21%402101c69517962663015296177e0d52%2112000042887637925%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895%3BpisId%3A5000000218625933&curPageLogUid=MBrhP1CvDp1N&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A32998504167%7C_p_origin_prod%3A 

## Pressure Transducer Options
Expensive
1/4 " NPT pressure transducer
- 0-200 bar
- 200degC max operating temperature
- Multiple output options (0-5V, 4-20mA, RS485)
- Multiple fitting options
- I really like this one and I think I'm going to go with it because the cheaper options have too many downsides
- https://www.aliexpress.com/item/1005008503787581.html?spm=a2g0o.productlist.main.1.1d2e6d117l32N8&algo_pvid=b4d70282-1f89-4fa4-9155-1635c237d348&algo_exp_id=b4d70282-1f89-4fa4-9155-1635c237d348-0&pdp_ext_f=%7B"order"%3A"81"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2195.98%2147.99%21%21%21438.66%21219.33%21%4021032e4e17962695436576773e0d0b%2112000045458198614%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=odyM6XKEioRB&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005008503787581%7C_p_origin_prod%3A 

## Pressure Washer Options:
WestingHouse (probably our best option)
- 2100 psi max (144 bar)
- 1800 psi rated (124 bar)
- 0.111 l/s max flow rate
- 0.076 l/s rated flow rate
- 152 CAD
- https://www.amazon.ca/Westinghouse-ePX3050-Electric-Pressure-Driveways/dp/B0DWC8Q8KD/ref=sr_1_9?crid=1UGTXR2DJZHQ&dib=eyJ2IjoiMSJ9.hy22hYz7RpDh1z9utc7BsguXqVzKWY4_ryzRBTCx70y_SkERa9zS5ZCt23PTtRJGIEFwOVrsAv6AJEZJigfTJiimQV9G3jsef615S4rw4_1mZObQKS-HJ5YolCduEP6dHHU-El1q2SNdSbx9Y1Iv_ypNeP56wqJ52q6omXyofoGuiigqPWG9k7Dy0a3P2kYgwc2NC9yadcqilksWz-tu-nNiGM-nasVc0fhe9tH2PyNr7Qv9KsTl5pc3FqVyIAidDtYLCNjBQSz5nADF4Y9AHXeKQtQxGVdLrKgkp5LJ3DA.mQbhnFUBxPhcE0M83-e4mDV6NHTtTSbgU4_xI4sasZg&dib_tag=se&keywords=pressure+washer&qid=1796237691&sprefix=pressure+washer%2Caps%2C269&sr=8-9


