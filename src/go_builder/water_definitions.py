"""Water and ion definitions for GROMACS topologies, taken from AmberTools (``leaprc.water.*``).

Generated with ``solvate._water_itp``; a test compares them with the installed AmberTools. They let
``gmx solvate``, ``gmx grompp`` and ``gmx genion`` work on a dry topology of the builder without AmberTools.
"""

# water model: ([ atomtypes ] rows, SOL, NA and CL molecule types)
WATER_DEFINITIONS = {
    "opc": (
        """OW_opc         8    16.00000     0.00000  A 3.166552081821470e-01 8.903586017365638e-01
HW_opc         1     1.00800     0.00000  A 0.000000000000000e+00 0.000000000000000e+00
EP_opc         0     0.00000     0.00000  A 0.000000000000000e+00 0.000000000000000e+00
Na_opc        11    22.99000     0.00000  A 2.613896838581434e-01 1.238607512866450e-01
Cl_opc        17    35.45000     0.00000  A 4.205041949245235e-01 2.840051924433135e+00
""",
        """[ moleculetype ]
SOL  2

[ atoms ]
1 OW_opc 1 SOL OW 1 0 16.000000
2 HW_opc 1 SOL HW1 1 0.679142001832919 1.008000
3 HW_opc 1 SOL HW2 1 0.679142001832919 1.008000
4 EP_opc 1 SOL MW 1 -1.35828399817806 0.000000

#ifndef FLEXIBLE
[ settles ]
1 1 0.0872433130 0.1371205100
#else
[ bonds ]
1 2 1 0.0872433130 462750.4
1 3 1 0.0872433130 462750.4
2 3 1 0.1371205100 462750.4
#endif

[ virtual_sites3 ]
4 1 2 3 1 0.1477206095 0.1477206095

[ exclusions ]
1 2 3 4
2 1 3 4
3 1 2 4
4 1 2 3

[ moleculetype ]
NA  1

[ atoms ]
1 Na_opc 1 NA NA 1 1.0 22.990000

[ moleculetype ]
CL  1

[ atoms ]
1 Cl_opc 1 CL CL 1 -1.0 35.450000
""",
    ),
    "tip3p": (
        """OW_tip3p       8    16.00000     0.00000  A 3.150752407130071e-01 6.359679988330078e-01
HW_tip3p       1     1.00800     0.00000  A 0.000000000000000e+00 0.000000000000000e+00
Na_tip3p      11    22.99000     0.00000  A 2.439280689400591e-01 3.658460321719459e-01
Cl_tip3p      17    35.45000     0.00000  A 4.477656958272717e-01 1.489127437055938e-01
""",
        """[ moleculetype ]
SOL  2

[ atoms ]
1 OW_tip3p 1 SOL OW 1 -0.834 16.000000
2 HW_tip3p 1 SOL HW1 1 0.417 1.008000
3 HW_tip3p 1 SOL HW2 1 0.417 1.008000

#ifndef FLEXIBLE
[ settles ]
1 1 0.0957200000 0.1513600000
#else
[ bonds ]
1 2 1 0.0957200000 462750.4
1 3 1 0.0957200000 462750.4
2 3 1 0.1513600000 462750.4
#endif

[ exclusions ]
1 2 3
2 1 3
3 1 2

[ moleculetype ]
NA  1

[ atoms ]
1 Na_tip3p 1 NA NA 1 1.0 22.990000

[ moleculetype ]
CL  1

[ atoms ]
1 Cl_tip3p 1 CL CL 1 -1.0 35.450000
""",
    ),
    "tip4pew": (
        """OW_tip4pew     8    16.00000     0.00000  A 3.164349302954738e-01 6.809460000403507e-01
HW_tip4pew     1     1.00800     0.00000  A 0.000000000000000e+00 0.000000000000000e+00
EP_tip4pew     0     0.00000     0.00000  A 0.000000000000000e+00 0.000000000000000e+00
Na_tip4pew    11    22.99000     0.00000  A 2.184483656918684e-01 7.047425000312318e-01
Cl_tip4pew    17    35.45000     0.00000  A 4.917760924090566e-01 4.879171602919333e-02
""",
        """[ moleculetype ]
SOL  2

[ atoms ]
1 OW_tip4pew 1 SOL OW 1 0 16.000000
2 HW_tip4pew 1 SOL HW1 1 0.524220000219511 1.008000
3 HW_tip4pew 1 SOL HW2 1 0.524220000219511 1.008000
4 EP_tip4pew 1 SOL MW 1 -1.04843999934147 0.000000

#ifndef FLEXIBLE
[ settles ]
1 1 0.0957200000 0.1513600000
#else
[ bonds ]
1 2 1 0.0957200000 462750.4
1 3 1 0.0957200000 462750.4
2 3 1 0.1513600000 462750.4
#endif

[ virtual_sites3 ]
4 1 2 3 1 0.1066413784 0.1066413784

[ exclusions ]
1 2 3 4
2 1 3 4
3 1 2 4
4 1 2 3

[ moleculetype ]
NA  1

[ atoms ]
1 Na_tip4pew 1 NA NA 1 1.0 22.990000

[ moleculetype ]
CL  1

[ atoms ]
1 Cl_tip4pew 1 CL CL 1 -1.0 35.450000
""",
    ),
}
