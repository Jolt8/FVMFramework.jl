

## Integrated Steam Boiler Feasibility
- Conclusions:
    - Definitely feasible, just not worth it for a variety of reasons:
    - Not really worth the cost (maybe like 500$ potentially saved over 10 000 hours)
    - Could potentially bring hydrogen cost down from $2.40/kg of H2 to $2.15/kg of H2
    - Very hard to control, it would likely require a separate steam generator just to get the reactor started
    - Not very adjustable
    - Building a separate electric steam generator first is easier to tackle

## Syngas return plug
Conclusions:
    - Adding a 2" plug to the syngas return basically doubles the heat recovered from the syngas
    - Also boosts conversion quite a bit

304, 800 mm, no plug	304, with 2" plug	310S, 600 mm, no plug	310S, with 2" plug
Heat recovered from syngas	373 W	685 W	354 W	708 W
Syngas outlet	514 °C	429 °C	542 °C	443 °C
Conversion	91%	94%	94%	97%
Fuel	508 g/h	478 g/h	468 g/h	427 g/h
Cost	$2.19/kg	$2.14/kg	$2.12/kg	$2.07/kg
Runs below 80% conversion	7%	4%	3%	2%


## Other potential gains:
1. Stepped flue gap (my favourite)

Only the bottom of the tube is near its temperature limit, but one gap is used for the whole length. Keep it wide at the bottom, where radiation does most of the work, and make it narrow higher up, where the wall has room to spare.

Going from 10 mm to 6 mm improves flue-side heat transfer by about 55%.
Cooling the exhaust from 548 to 450 °C would recover about 560 W, or 23% of the reformer's heat.
You chose 10 mm to forgive an off-centre tube. A rod wrapped in a spiral around the tube would centre it, so a narrower gap becomes practical.
The narrow section adds pressure drop, so check the blower.

2. Preheat the air with the exhaust

You're not using the exhaust to make steam, so that heat is free.

Air heated to 300 °C	Fuel saved	Worth over 10,000 h
All of it	~23%	~$240
Dilution air only	~10%	~$100

That last column is also the most the heat exchanger can cost before it stops paying off. I'd start with dilution air only, because preheating the premixed air makes flashback more likely.