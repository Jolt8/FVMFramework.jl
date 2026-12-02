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

- -2 SAE O-ring Boss to 1/8" NPT 
    - https://greggdistributors.ca/hose-and-fittings/Hydraulic-Fittings/Hydraulic-Adapters/steel-hydraulic-hose-adapters/bre64050202o?srcid=search 
    - search up item code: 6405-02-02
    - Had notebookLM find some options: https://notebook.google.com/notebook/4462e421-f1b0-467f-a87f-788461180dca 
    - (-2 ORB to 1/8" female npt) https://www.hpcouplers.com/collections/foster-orb-stainless-fittings/products/foster-fss316-6405-02-02 
    
- Valves (these aren't backpressure valves, but they might be good enough)
    - (1/4" compression tube x 1/4" compression tube) needle valve (8$ CAD):
        - https://www.aliexpress.com/item/1005008613097798.html?spm=a2g0o.productlist.main.3.255033afxgG8iJ&algo_pvid=bb341c0b-50dc-406e-8971-69bec36fd5a0&algo_exp_id=bb341c0b-50dc-406e-8971-69bec36fd5a0-2&pdp_ext_f=%7B"order"%3A"29"%2C"eval"%3A"1"%2C"fromPage"%3A"search"%7D&pdp_npi=6%40dis%21CAD%2115.21%217.60%21%21%2110.41%215.20%21%402101e75417961507230514121e1096%2112000045950540688%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3Ae124a6b7%3Bm03_new_user%3A-29895&curPageLogUid=OPcEsNbTc3So&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005008613097798%7C_p_origin_prod%3A

- Instrumentation Tees
    - (1/4" compression tube x 1/4" compression tube x M20 female thread 16$) 
        - https://www.aliexpress.com/item/1005009037956965.html?spm=a2g0o.productlist.main.26.6ca9iPj2iPj2Vs&algo_pvid=07752808-a413-438a-b6ea-5d85b43b9bad&algo_exp_id=07752808-a413-438a-b6ea-5d85b43b9bad-25&pdp_ext_f=%7B%22order%22%3A%2212%22%2C%22eval%22%3A%221%22%2C%22fromPage%22%3A%22search%22%7D&pdp_npi=6%40dis%21CAD%2116.94%2113.38%21%21%2177.14%2160.93%21%402101c28d17961523097227037e0fb0%2112000047671812333%21sea%21CA%210%21ABX%211%210%21n_tag%3A-29910%3Bd%3A7012a332%3Bm03_new_user%3A-29895&curPageLogUid=RhUPqvduU46o&utparam-url=scene%3Asearch%7Cquery_from%3A%7Cx_object_id%3A1005009037956965%7C_p_origin_prod%3A


