# Bicycle presets

`vind time --bike road|city` (or `vind.power.cyclist_parameters(mass,
bike)`) selects the parameters of the bicycle and of the position of the
cyclist. Single values can be changed with `--bike-mass`, `--cd`, `--area`
and `--crr` (or keyword arguments).

| Parameter | `road` (default) | `city` | Source of the `city` value |
|---|---|---|---|
| Bicycle mass `m_b` [kg] | 10.6 | 22.0 | Gazelle Classic: 21.6 to 22 kg (manufacturer and dealer listings). |
| Drag coefficient `c_d` [-] | 0.7 | 1.0 | Estimate, see below. |
| Frontal area `A` [m^2] | 0.4 | 0.6 | Estimate, see below. |
| Drag area `c_d A` [m^2] | 0.28 | 0.60 | Estimate: upright commuter position. |
| Rolling friction `mu` [-] | 0.004 | 0.007 | Estimate from tests of similar tyres, see below. |
| Wheel inertia `I_w` [kg m^2] | 0.28 | 0.40 | Estimate, see below. |
| Wheel circumference [m] | 2.105 | 2.25 | 40-635 tyres: pi x (635 + 2 x 40) mm. |
| Drive efficiency `eta` [-] | 0.975 | 0.955 | Kyle and Berto (2001), Shimano 3-speed hub, gear 2. |
| Bearing friction `beta_0`, `beta_1` | 0.091 N, 0.0087 N s/m | same | Not changed. |

`road` is the road bike of Dahmen et al. (2011), Table 1 (racing
position, light wheels, narrow tyres).

## The city bike

The `city` preset is a classic Dutch city bike: the **Gazelle Classic**
with a **Shimano Nexus 3** hub, ridden **in gear 2**, in an upright
position, on asphalt. Gazelle lists for the Classic: weight 21.6 to 22 kg
(by frame size), Shimano Nexus 3 rear hub, a Shimano hub dynamo in the
front wheel, double-walled aluminium rims, and CST Classic Tradition tyres
in the size 40-635 (the traditional Dutch "28 x 1 1/2").

**Drive efficiency (good).** Gear 2 of the Nexus 3 is direct drive (ratio
1.00; gears 1 and 3: 0.733 and 1.364). Kyle and Berto (2001, Table 1)
measured the Shimano 3-speed hub with chain and sprockets:

| Input power | Gear 1 | Gear 2 | Gear 3 |
|---|---|---|---|
| 80 W | 90.5 % | 93.5 % | 87.2 % |
| 150 W | 93.0 % | 93.9 % | 88.6 % |
| 200 W | 93.2 % | 95.0 % | 87.2 % |

Their values include the losses of the drive of their ergometer wheel; the
paper says that the real transmission efficiencies are 2 to 2.5 % higher.
At about 100 W (a usual power on a city bike), gear 2 gives 93.6 % + 2 % =
95.6 %; the preset uses 0.955. In gear 1 the efficiency is about 2 % lower,
and in gear 3 about 6 % lower. A dirty chain or old grease can reduce it
further.

**Drag (estimate).** No measured drag area of a Dutch city bike was found.
Cycling calculators give 0.5 to 0.65 m^2 for an upright city or commuter
position (for comparison: 0.30 to 0.40 m^2 for a road bike on the hoods),
and one guide on CdA measurement gives up to about 0.8 m^2 for an upright
city bike. The preset uses 0.6 m^2 (as `c_d` = 1.0 and `A` = 0.6 m^2). A
large rider, a coat or a basket gives more; the value has the largest
effect on the time at normal speeds. It can be measured with a power meter
and the "virtual elevation" method.

**Rolling resistance (estimate).** The CST Classic Tradition tyre has no
published test. Similar city and touring tyres, tested on a drum at 60 psi
(4.1 bar) by bicyclerollingresistance.com, have `mu` = 0.0055 (Schwalbe
Marathon Efficiency) to 0.0076 (Schwalbe Marathon Plus); the Schwalbe
Marathon has 0.0064. City tyres are often ridden at a lower pressure. The
preset uses 0.007.

**Wheel inertia (estimate).** The aluminium rims and the 40 mm tyres are
heavier than road wheels: approximately 1.6 kg of rim, tyre and tube for
each wheel at a radius of 0.35 m gives about 0.2 kg m^2 for each wheel.
The preset uses 0.40 kg m^2. This value changes only the accelerations.

**Not included.** The drag of the hub dynamo (larger with the lights on),
the roller brakes, a load on the carrier, and the stops at traffic lights
and junctions (see the limits in the README).

## References

- T. Dahmen, R. Byshko, D. Saupe, M. Röder, S. Mantler (2011). Validation
  of a model and a simulator for road cycling on real tracks. Sports
  Engineering 14:95-110.
- C. R. Kyle, F. Berto (2001). The mechanical efficiency of bicycle
  derailleur and hub-gear transmissions. Human Power 52:3-11.
  https://www.ihpva.org/HParchive/PDF/hp52-2001.pdf (read; Table 1).
- Gazelle Classic, specifications:
  https://www.gazellebikes.com/en-gb/bikes/classic
- Shimano Nexus 3 gear ratios: https://www.sheldonbrown.com/shimano333.html
- Rolling resistance tests:
  https://www.bicyclerollingresistance.com (Schwalbe Marathon family,
  touring tyres).
