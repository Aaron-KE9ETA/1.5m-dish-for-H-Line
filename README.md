# 1.5 m mesh dish skeleton (3D-printable)

A 1.5 m parabolic dish frame for the H-line telescope, meant to be covered with fine metal mesh.
Every printed part fits an **Anycubic Kobra 3 Max** (420 × 420 × 500 mm bed). The largest part is 311 mm across. 58 printed parts in total.

- `stl/`: printable parts, already laid flat in print orientation
- `assembly_preview.stl` / `.png`: the whole frame assembled (mesh not shown)
- `parts_overview.png`: every part with its size
- `parts_report.json`: sizes, volumes, strut and hoop lengths, surface-error estimate
- `make_dish.py`: the parametric generator. Change the numbers at the top and re-run it (`pip install manifold3d trimesh numpy`, then `python3 make_dish.py stl`). `BED=240 python3 make_dish.py stl` makes the 4-segment version for a 250 mm bed

## Printable Files

https://www.thingiverse.com/thing:7455623

**NOTE: First print has not been completed yet, and files will likely change before final version**

## Dish geometry (assumptions, all changeable in the script)

| | |
|---|---|
| Diameter | 1500 mm |
| Focal ratio f/D | 0.40 (focal length 600 mm), chosen to suit the two-#10-can feed |
| Depth at rim | 234 mm |
| Ribs | 12, C-channel, 55 mm deep, top edge is the exact parabola |
| Surface hoops | 3 rings of 1/2" PEX at r = 330, 540, 735 mm |
| Feed support | 4 struts of 1/2" EMT conduit to a sliding collar on the can |
| Can OD | 157.5 mm (collar bore 158.3 mm). **Measure your can and change `CAN_OD` if it differs** |

**Surface accuracy:** ribs and hoops sit exactly on the paraboloid. I modelled the mesh between them as a slack-free membrane, which is the worst case. That gives about 6 mm peak and 1.8 mm rms error, so about 99 % Ruze efficiency at 21 cm. Stiff hardware cloth tied every 50 mm should do at least that well. The real limit will be how carefully you tension and tie the mesh.

**Fits (v3, 2026-12-18):** the rib roots are now 12.7 mm (1/2 inch) thick and sit in 13.7 mm hub slots, which gives 1 mm of total clearance (0.5 mm each side). The inner splice plates already had 1.2 mm of clearance between the rib flanges. Bolted faces (splice plates, rim brackets, collar sockets) clamp flat, so they need no gap. **Only hub.stl and rib_seg1.stl changed from v2.** In v3.1 (2026-12-20), the hub's 4 mount holes moved to the middle of their triangular pockets, so only hub.stl changed. Any other v2 parts you've printed are still good.

## Print list (Kobra 3 Max)

| File | Qty | Size (mm) | Notes |
|---|---|---|---|
| rib_seg1 | 12 | 306 × 306 × 12.7 | Flat side down. Inner half (hub to r = 415 mm), with the 12.7 mm root block. **Changed in v3** |
| rib_seg2 | 12 | 310 × 310 × 12 | Flat side down. Outer half |
| splice_outer_j1 | 12 | 56 × 100 × 4 | Curved to match the rib at the joint, on the flat side |
| splice_inner_j1 | 12 | 95 × 95 × 6.5 | Fits between the rib flanges |
| hub | 1 | 200 × 200 × 59 | Base down. 20–25 % infill is fine. **Changed in v3** (13.7 mm slots) |
| rim_strut_bracket | 4 | 114 × 130 × 31 | Plate down. Use tree supports inside the bore if your bridging is weak |
| feed_collar | 1 | 230 × 230 × 40 | Upright, no supports |
| collar_strut_socket | 4 | 63 × 65 × 31 | Tab down, same bore note as the brackets |

**Material:** use PETG (UV-stable PETG if you can find it) or ASA. Don't use PLA, because it softens and creeps on a hot roof. The Kobra 3 Max is open-frame, so PETG is the easier choice. ASA needs a draft shield or enclosure. Paint PETG parts with a light-colored exterior paint for UV.
**Settings:** 0.4 mm nozzle, 4 walls, 5 top and bottom layers, 30 % gyroid infill.
**Filament:** about 5.1 L of solid volume. Expect roughly 4–4.5 kg of filament at those settings, so plan on 5 spools. The 24 rib segments take most of the print time. Two or three segments fit on one plate (nest them).

## Hardware (bill of materials)

| Item | Qty | Use |
|---|---|---|
| M4 × 20 bolt + nyloc nut + 2 washers | 48 | Rib splices (4 per joint × 12 joints) |
| M5 × 30 bolt + nyloc nut + washers | 24 | Ribs to hub (2 per rib) |
| M5 × 16 bolt + nyloc nut + washers | 8 | Rim brackets to ribs (2 per bracket) |
| M5 × 25 bolt + nyloc nut + washers | 8 | Collar sockets to collar lugs |
| M5 × 12 screw (thread-forming into 4.3 mm pilot) | 8 | Feed-collar set screws |
| M8 bolts | 4 | Hub to the mount plate, on a 168 mm bolt circle (119 mm square), each centred in its hub pocket |
| 1/2" PEX tubing (15.9 mm OD) | about 11 m | Hoops: 2.07 m, 3.39 m and 4.62 m. Cut each about 50 mm long, then trim to fit |
| 1/2" PEX couplers | 3 | Close each hoop. Brass crimp or push-fit both work |
| 1/2" EMT conduit | 4 × 770 mm | Feed struts. Cut length assumes the default can and collar position |
| UV-resistant zip ties (≥ 3.6 mm wide) | ~250 | Mesh to ribs, hoops lashed into notches |
| Mesh | about 2.0 m² plus overlap | See below |

**Mesh:** galvanized 1/4" (6 mm) hardware cloth is the best choice. Aluminum insect screen also works, and 1/2" hardware cloth is the coarsest you should use. All of these are far finer than the λ/10 ≈ 21 mm limit. Cut 12 gores, one per bay. Each gore measured flat along the rib arc:

| Distance along rib from hub edge (mm) | 0 | 100 | 200 | 300 | 410 | 520 | 635 | 692 (rim) |
|---|---|---|---|---|---|---|---|---|
| Gore width rib-to-rib (mm) | 54 | 105 | 157 | 209 | 262 | 314 | 367 | 393 |

Add about 15 mm of overlap on each side so neighboring gores overlap on top of each rib. Cover the hub with a 220 mm mesh disc.

## Assembly

1. **Ribs:** bolt seg1 to seg2 with the splice plates: `splice_outer_j1` on the flat side and `splice_inner_j1` between the flanges. Make all 12 ribs and lay one on a flat floor with a straightedge to check them against each other.
2. **Hub:** drop each rib's 12.7 mm root block (the inner end, with no flanges) into a hub slot and bolt it with 2 × M5 × 30. All ribs face the same way (flat side clockwise when viewed from the front).
3. **Hoops:** feed each PEX length around the ribs, press it into the notches and close it with a coupler. Lash it down with the zip-tie holes beside each notch. The hoops pull the ribs into a true circle and stop them from twisting.
4. **Mesh:** zip-tie the gores over the ribs through the holes just under the top flange, every 50 mm. Tie the mesh to the hoops between ribs too. Work from the center outward and keep the mesh snug. Don't pull it so hard that the hoops flatten.
5. **Feed:** bolt the 4 rim brackets to the flat side of ribs 1, 4, 7 and 10 (every third rib). Bolt the 4 collar sockets to the collar lugs, push the struts in, and slide the collar onto the can. The collar's bottom edge sits 20 mm above the can mouth when the mouth is at the nominal focus (600 mm above the vertex). To find the real focus, slide the can and run the Sun-scan check from the measurement guide, then lock it with the set screws.
6. **Mount:** bolt the hub to the tilt plate with 4 × M8. The 40 mm hole in the hub is for the coax.

## Things to check before you print everything

- **Can OD:** the collar bore assumes 157.5 mm. Measure your can and re-run the script if it differs.
- **Test print first:** print one rib_seg1, one rib_seg2 and the two splice plates. Bolt them together and check the joint stiffness and how the PEX fits in the notch. The notch is 16.4 mm wide and open at the top.
- **Wind:** the mesh frame weighs much less than the stamped-iron cooker (about 9 kg with struts and mesh, against about 30 lb). The open mesh also catches less wind. Still keep the roof tie-downs from the mount plan.
