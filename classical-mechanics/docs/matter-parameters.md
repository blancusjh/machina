# Matter-derived physical parameters

The references were regenerated before changing the matter assembly. Masses are kg;
moments of inertia are kg m², centre-of-mass coordinates are metres, angles are radians.
Values below compare the supplied disk/arbor parameters with integrals of the occupied
prism unions. Overlap counts once; bores and spaces between spokes contribute no matter.

The example declares uniform material density explicitly: 8,800 kg/m³ for Antikythera
and 8,700 kg/m³ for the demonstration. This declaration applies to the complete
physical bodies, including the resting frame. Presentation finishes do not declare
different physical materials. No material density is a library default.

A gear row includes its wheel volume and its separately attached hub, where present.
A body row additionally includes the shafts, hands and other volumes attached to it.
The crank is a new hinged body about the lateral axis, with the existing 1:1 ideal
transmission to the drive shaft. The old model had no crank mass or independent inertia.

The full tensors and centres of mass are retained in [the parameter data](matter-parameters.json).
Old supplied body tensors are diagonal in their material frames; the old frame
tensor follows the original box integrals. Configured moving-body reference points
remain on the hinges, so the tensors at those points follow Steiner’s theorem.
Carrier orbital inertia follows the carried masses and attachment positions.
Off-diagonal terms of the kinetic mass form retain moving-reference coupling.

## Antikythera

| Gear | Old mass | New mass | Old axial inertia | New axial inertia |
|---|---:|---:|---:|---:|
| b1 | 0.233321399629 | 0.0433544872853 | 0.000492285007733 | 7.83168597087e-05 |
| a1 | 0.010713737738 | 0.0104743620502 | 1.03798119602e-06 | 1.02795046837e-06 |
| b2 | 0.01415475986 | 0.0138038630292 | 1.81180926208e-06 | 1.79748333624e-06 |
| c1 | 0.00499010577096 | 0.00489184351419 | 2.25178522915e-07 | 2.22696998595e-07 |
| c2 | 0.00796205242126 | 0.00781280961374 | 5.73267774331e-07 | 5.67871851983e-07 |
| d1 | 0.00199051310531 | 0.00193470218154 | 3.58292358957e-08 | 3.52930951456e-08 |
| d2 | 0.0557378227007 | 0.0118850794286 | 2.80936044481e-05 | 6.3759955103e-06 |
| e2 | 0.003538689965 | 0.00346060677878 | 1.1323807888e-07 | 1.11836068654e-07 |
| e5 | 0.00863937979737 | 0.00844304237153 | 6.7495154667e-07 | 6.68714641827e-07 |
| k1 | 0.00863937979737 | 0.00847090137606 | 6.7495154667e-07 | 6.68734694424e-07 |
| k2 | 0.00865610563666 | 0.00838138546346 | 6.77567488842e-07 | 6.71004635737e-07 |
| e6 | 0.00865610563666 | 0.00847470328436 | 6.77567488842e-07 | 6.71321334403e-07 |
| e1 | 0.00360089349954 | 0.00350905589118 | 1.17254094579e-07 | 1.15798400661e-07 |
| b3 | 0.00360089349954 | 0.00350905589118 | 1.17254094579e-07 | 1.15798400661e-07 |
| l1 | 0.00499010577096 | 0.00489184351419 | 2.25178522915e-07 | 2.22696998595e-07 |
| l2 | 0.00970720714033 | 0.00950854019987 | 8.52110776787e-07 | 8.4451815905e-07 |
| m1 | 0.031848209685 | 0.00765967852111 | 9.17228438929e-06 | 2.58795005958e-06 |
| m2 | 0.000777544181763 | 0.000741614611125 | 5.46710752802e-09 | 5.37847753221e-09 |
| m3 | 0.00272324544226 | 0.00265456230017 | 6.70627000352e-08 | 6.61320821364e-08 |
| e3 | 0.185767177775 | 0.0344137540325 | 0.000312065264194 | 4.97730998694e-05 |
| e4 | 0.122140095823 | 0.0234871844599 | 0.000134903735837 | 2.38146673243e-05 |
| n1 | 0.00970720714033 | 0.00950854019987 | 8.52110776787e-07 | 8.4451815905e-07 |
| n2 | 0.0112277379847 | 0.0109863307627 | 1.13996627226e-06 | 1.13025085644e-06 |
| n3 | 0.000777544181763 | 0.000741614611125 | 5.46710752802e-09 | 5.37847753221e-09 |
| o1 | 0.0124407069082 | 0.012165379781 | 1.39957952717e-06 | 1.38803970058e-06 |
| p1 | 0.0124407069082 | 0.012165379781 | 1.39957952717e-06 | 1.38803970058e-06 |
| p2 | 0.000497628276329 | 0.000468532378853 | 2.23932724348e-09 | 2.22005152669e-09 |
| q1 | 0.0124407069082 | 0.012165379781 | 1.39957952717e-06 | 1.38803970058e-06 |
| f1 | 0.00970720714033 | 0.00950854019987 | 8.52110776787e-07 | 8.4451815905e-07 |
| f2 | 0.00311017672705 | 0.00303818777346 | 8.74737204484e-08 | 8.63437064667e-08 |
| g1 | 0.0100769725957 | 0.00986788712355 | 9.18264127779e-07 | 9.10172623072e-07 |
| g2 | 0.00138230076758 | 0.00133561483862 | 1.72787595947e-08 | 1.69912329918e-08 |
| h1 | 0.0124407069082 | 0.012165379781 | 1.39957952717e-06 | 1.38803970058e-06 |
| h2 | 0.000777544181763 | 0.000741614611125 | 5.46710752802e-09 | 5.37847753221e-09 |
| i1 | 0.0124407069082 | 0.012165379781 | 1.39957952717e-06 | 1.38803970058e-06 |

| Body | Old mass | New mass | Old axial inertia | New body axial inertia | New inertia including carried matter |
|---|---:|---:|---:|---:|---:|
| frame | 1.0168576 | 10.1549144737 | 0.0112237352363 | 0.201121254097 | prescribed rest |
| B | 0.247476159489 | 0.0618222889702 | 0.000346411514675 | 8.76480150031e-05 | 8.76480150031e-05 |
| A | 0.010713737738 | 0.0119819802581 | 1.03818119602e-06 | 1.04341953495e-06 | 1.04341953495e-06 |
| C | 0.0129521581922 | 0.0129071984919 | 7.98646297245e-07 | 7.90691489104e-07 | 7.90691489104e-07 |
| D | 0.057728335806 | 0.0140063218486 | 1.97015523496e-05 | 6.41139417864e-06 | 6.41139417864e-06 |
| E | 0.0121780697624 | 0.0120713982418 | 7.8838962555e-07 | 7.80586175985e-07 | 7.80586175985e-07 |
| E3 | 0.307907273598 | 0.0585006121629 | 0.000323698652306 | 7.35889564941e-05 | 8.42165997375e-05 |
| K1 | 0.00863937979737 | 0.00853501215082 | 6.7515154667e-07 | 6.70870763836e-07 | 6.70870763836e-07 |
| K2 | 0.00865610563666 | 0.00845285231646 | 6.77767488842e-07 | 6.74523335698e-07 | 6.74523335698e-07 |
| E6 | 0.0122569991362 | 0.0121992963323 | 7.95021583421e-07 | 7.87319191854e-07 | 7.87319191854e-07 |
| B3 | 0.00360089349954 | 0.00908423514867 | 1.17454094579e-07 | 6.61731084468e-06 | 6.61731084468e-06 |
| L | 0.0146973129113 | 0.0149845848053 | 1.0774892997e-06 | 1.06756888364e-06 | 1.06756888364e-06 |
| M | 0.0353489993091 | 0.0117316450446 | 6.49332888007e-06 | 2.65986487717e-06 | 2.65986487717e-06 |
| N | 0.0217124893068 | 0.175830107057 | 1.99774415657e-06 | 0.000552831894631 | 0.000552831894631 |
| O | 0.0124407069082 | 0.0140156875857 | 1.39977952717e-06 | 1.39311433668e-06 | 1.39311433668e-06 |
| P | 0.0129383351845 | 0.0127979863168 | 1.40201885442e-06 | 1.3903559791e-06 | 1.3903559791e-06 |
| Q | 0.0124407069082 | 0.0137612504342 | 1.39977952717e-06 | 1.39296027836e-06 | 1.39296027836e-06 |
| F | 0.0128173838674 | 0.0127492733374 | 9.39784497235e-07 | 9.30984504043e-07 | 9.30984504043e-07 |
| G | 0.0114592733632 | 0.165190603859 | 9.35742887374e-07 | 0.000551778539724 | 0.000551778539724 |
| H | 0.01321825109 | 0.0130739097013 | 1.4052466347e-06 | 1.39351431941e-06 | 1.39351431941e-06 |
| I | 0.0124407069082 | 0.0132523761312 | 1.39977952717e-06 | 1.39265216173e-06 | 1.39265216173e-06 |
| crank | undeclared | 0.0662042077327 | undeclared | 9.29000713771e-06 | 9.29000713771e-06 |

### Ten-second trajectories

| Quantity | Old final value | New final value | Largest absolute change over the trajectory |
|---|---:|---:|---:|
| B_angle | 2.01771288897 | 1.04753696316 | 0.97017592581 |
| A_angle | -9.41599348184 | -4.88850582809 | 4.52748765375 |
| C_angle | -3.39825328668 | -1.76427278006 | 1.63398050662 |
| D_angle | 6.79650657336 | 3.52854556012 | 3.26796101324 |
| E_angle | -26.973635463 | -14.0039151917 | 12.9697202713 |
| E3_angle | -0.227153421769 | -0.117931350349 | 0.10922207142 |
| K1_angle | 26.5193286195 | 13.768052491 | 12.7512761285 |
| K2_angle | 26.6282775261 | 13.877160516 | 12.7511170101 |
| E6_angle | -27.0825843696 | -14.1130232167 | 12.9695611529 |
| B3_angle | 27.0825843696 | 14.1130232167 | 12.9695611529 |
| L_angle | -3.39825328668 | -1.76427278006 | 1.63398050662 |
| M_angle | 1.87611900202 | 0.974025597326 | 0.902093404694 |
| N_angle | -0.530977076044 | -0.275667621885 | 0.255309454159 |
| O_angle | 0.504428222242 | 0.26188424079 | 0.242543981452 |
| P_angle | 0.132744269011 | 0.0689169054712 | 0.0638273635398 |
| Q_angle | -0.0265488538022 | -0.0137833810942 | 0.012765472708 |
| F_angle | 0.805751760239 | 0.418322525766 | 0.387429234473 |
| G_angle | -0.447639866799 | -0.232401403203 | 0.215238463596 |
| H_angle | 0.149213288933 | 0.0774671344011 | 0.0717461545319 |
| I_angle | -0.0373033222333 | -0.0193667836003 | 0.017936538633 |
| energy | 9.41599306096e-05 | 4.88850598553e-05 | 4.52748707543e-05 |

The new crank angle ends at 4.88850582809 rad and follows the opposite
drive angle through its ideal transmission. The same imposed torque acts on a
different, fully declared mass distribution, so acceleration and energy change.
Astronomical gear ratios and the pin-and-slot geometry remain constrained.
## Demonstration

| Gear | Old mass | New mass | Old axial inertia | New axial inertia |
|---|---:|---:|---:|---:|
| Input 24 | 0.0629725964227 | 0.060506988406 | 1.81361077697e-05 | 1.78560402234e-05 |
| Intermediate 48 | 0.251890385691 | 0.248748205396 | 0.000290177724316 | 0.000287465576893 |
| Compound 12 | 0.0236147236585 | 0.0218692047696 | 1.70026010341e-06 | 1.68446537609e-06 |
| Output 36 | 0.141688341951 | 0.138901132722 | 9.18140455843e-05 | 9.0753053715e-05 |

| Body | Old mass | New mass | Old axial inertia | New body axial inertia | New inertia including carried matter |
|---|---:|---:|---:|---:|---:|
| frame | 1.0168576 | 3.654 | 0.0112237352363 | 0.0354185265 | prescribed rest |
| Input shaft | 0.0629725964227 | 0.060506988406 | 1.81361077697e-05 | 1.78560402234e-05 | 1.78560402234e-05 |
| Compound shaft | 0.275505109349 | 0.270617410166 | 0.000291877984419 | 0.000289150042269 | 0.000289150042269 |
| Output shaft | 0.141688341951 | 0.138901132722 | 9.18140455843e-05 | 9.0753053715e-05 | 9.0753053715e-05 |

### Ten-second trajectories

| Quantity | Old final value | New final value | Largest absolute change over the trajectory |
|---|---:|---:|---:|
| Input shaft_angle | 73.3868659642 | 73.9581142231 | 0.5712482589 |
| Compound shaft_angle | -36.6934329821 | -36.9790571116 | 0.2856241295 |
| Output shaft_angle | 12.2311443274 | 12.3263523705 | 0.0952080431 |
| energy | 0.00752599858447 | 0.00758114036021 | 5.514177574e-05 |

The same initial angular velocities and applied torque are used. Changes in
acceleration follow the inertia of the toothed, bored wheels rather than disks.

## Verification

Closed-form region checks cover boxes, offset prisms (Steiner), cylinders and annuli.
Spatial union checks cover rotated boxes, crossed prisms and contained prisms.
Particle checks establish the full rigid-body quantities of motion, reference-point
coupling, carrier kinetic energy and both momentum observables. The seed-based
Eigen oracle also checks the positive quadratic-form inverse.

A full-train coast at steps 1/120, 1/240 and 1/480 s gave relative energy changes
5.6078e-11, 1.4019e-11 and 3.5125e-12, respectively: second-order convergence.
General contact reactions remain unimplemented; the solid sweep detects and rejects
penetration. Carried reduced-coordinate evolution currently requires parallel hinge
axes and a resting or hinged support. Free rigid bodies retain the complete spatial
moving-reference formulation.
