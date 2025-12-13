(* ::Package:: *)

(* ITU-R P.528-5 Implementation in Wolfram Language *)
(* Aeronautical propagation prediction model for VHF, UHF and SHF bands *)

BeginPackage["WolframRadio`ITUROP528`"]

(* Exported functions *)
P528::usage = "P528[dKM, h1Meter, h2Meter, fMHz, polarization, timePercent] calculates the basic transmission loss according to ITU-R P.528-5";
P528ValidateInputs::usage = "P528ValidateInputs checks input parameters for validity";

(* Constants *)
PiValue = N[Pi];
a0Km = 6371.0; (* Average Earth radius in km *)
aeKm = 9257.0; (* Effective Earth radius in km *)
Ns = 341; (* Standard atmosphere refractivity *)
epsilonR = 15.0; (* Relative permittivity *)
sigma = 0.005; (* Conductivity *)
Third = 1/3;
LOSEpsilon = 0.00001;

(* Polarization constants *)
Horizontal = 0;
Vertical = 1;

(* Propagation modes *)
ModeNotSet = 0;
ModeLOS = 1;
ModeDiffraction = 2;
ModeScattering = 3;

Begin["`Private`"]

(* Data tables for Nakagami-Rice distribution *)
(* These are approximated values based on the C++ implementation *)
NakagamiRiceCurves = {
    (* K = -40 distribution *)
    {-0.1417, -0.1252, -0.1004, -0.0784, -0.0634, -0.0515, -0.0321, -0.0155, 0.0, 0.0156, 0.0323, 0.0518, 0.0639, 0.0791, 0.1016, 0.1271, 0.1441},
    (* K = -20 distribution *)
    {-0.7676, -0.6811, -0.5497, -0.4312, -0.3504, -0.2856, -0.1790, -0.0870, 0.0, 0.0878, 0.1828, 0.2953, 0.3651, 0.4537, 0.5868, 0.7390, 0.8420},
    (* K = -10 distribution *)
    {-1.3183, -1.1738, -0.9524, -0.7508, -0.6121, -0.5003, -0.3151, -0.1537, 0.0, 0.1564, 0.3269, 0.5308, 0.6585, 0.8218, 1.0696, 1.3572, 1.5544},
    (* K = -5 distribution *)
    {-1.6263, -1.4507, -1.1805, -0.9332, -0.7623, -0.6240, -0.3940, -0.1926, 0.0, 0.1969, 0.4127, 0.6722, 0.8355, 1.0453, 1.3660, 1.7417, 2.0014},
    (* K = 0 distribution *)
    {-1.9963, -1.7847, -1.4573, -1.1557, -0.9462, -0.7760, -0.4916, -0.2410, 0.0, 0.2478, 0.5209, 0.8519, 1.0615, 1.3326, 1.7506, 2.2463, 2.5931},
    (* K = 5 distribution *)
    {-2.3494, -2.1060, -1.7270, -1.3769, -1.1301, -0.9306, -0.5963, -0.2936, 0.0, 0.3026, 0.6348, 1.0412, 1.3032, 1.6398, 2.1670, 2.7965, 3.2393},
    (* K = 10 distribution *)
    {-2.6932, -2.4217, -1.9954, -1.6018, -1.3194, -1.0924, -0.7120, -0.3601, 0.0, 0.3728, 0.7664, 1.2532, 1.5744, 1.9820, 2.6331, 3.4119, 3.9623},
    (* K = 15 distribution *)
    {-3.0322, -2.7354, -2.2655, -1.8325, -1.5162, -1.2631, -0.8399, -0.4415, 0.0, 0.4439, 0.8998, 1.4727, 1.8597, 2.3447, 3.1356, 4.0810, 4.7526},
    (* K = 20 distribution *)
    {-3.3686, -3.0488, -2.5385, -2.0696, -1.7211, -1.4430, -0.9799, -0.5375, 0.0, 0.5420, 1.0614, 1.7264, 2.1861, 2.7555, 3.6998, 4.8313, 5.6398},
    (* K = 25 distribution *)
    {-3.7037, -3.3630, -2.8151, -2.3132, -1.9342, -1.6320, -1.1315, -0.6471, 0.0, 0.6506, 1.2443, 2.0073, 2.5466, 3.2076, 4.3176, 5.6565, 6.6197}
};

(* Percentages for interpolation *)
PValues = {1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 85.0, 90.0, 95.0, 99.0, 99.5, 99.9};

(* Validation function *)
P528ValidateInputs[dKM_, h1Meter_, h2Meter_, fMHz_, polarization_, timePercent_] := Module[
    {valid = True, warnings = {}},
    
    (* Check distance *)
    If[dKM < 0, AppendTo[warnings, "Distance must be non-negative"]; valid = False];
    
    (* Check heights *)
    If[h1Meter < 1.5 || h1Meter > 20000, 
       AppendTo[warnings, "Height 1 must be between 1.5 and 20000 meters"]];
    If[h2Meter < 1.5 || h2Meter > 20000, 
       AppendTo[warnings, "Height 2 must be between 1.5 and 20000 meters"]];
    
    (* Check frequency *)
    If[fMHz < 100 || fMHz > 30000, 
       AppendTo[warnings, "Frequency must be between 100 and 30000 MHz"]; valid = False];
    
    (* Check polarization *)
    If[!MemberQ[{Horizontal, Vertical}, polarization], 
       AppendTo[warnings, "Polarization must be Horizontal (0) or Vertical (1)"]; valid = False];
    
    (* Check time percentage *)
    If[timePercent < 1 || timePercent > 99, 
       AppendTo[warnings, "Time percentage must be between 1 and 99"]; valid = False];
    
    {valid, warnings}
]

(* Helper function for terminal geometry calculations *)
TerminalGeometry[fMHz_, hRKM_] := Module[
    {hEKM, deltaHKM, dRKM, aKM, phiRad, thetaRad, aADB},

    (* Calculate effective height *)
    hEKM = hRKM + (120/N[fMHz^(2/3)]);

    (* Calculate ray-traced horizon distance *)
    dRKM = Sqrt[2*a0Km*(hEKM - hRKM)];

    (* Calculate total ray path length to horizon *)
    aKM = Sqrt[a0Km^2 + dRKM^2];

    (* Calculate central angle *)
    phiRad = ArcTan[dRKM/a0Km];

    (* Calculate incident angle *)
    thetaRad = PiValue/2 - phiRad;

    (* Calculate median atmospheric absorption loss *)
    (* Simplified approximation - in real implementation this would use ITU-R P.676 *)
    aADB = 0.001*fMHz*hRKM; (* Placeholder - needs proper implementation *)

    <|
        "hRKM" -> hRKM,
        "hEKM" -> hEKM,
        "deltaHKM" -> hEKM - hRKM,
        "dRKM" -> dRKM,
        "aKM" -> aKM,
        "phiRad" -> phiRad,
        "thetaRad" -> thetaRad,
        "aADB" -> aADB
    |>
]

(* Smooth Earth Diffraction calculation *)
SmoothEarthDiffraction[d1KM_, d2KM_, fMHz_, d0KM_, polarization_] := Module[
    {aDDB},

    (* Simplified implementation - in real implementation this would follow ITU-R P.528 Annex 2 Section 10 *)
    (* Using approximate formula for demonstration *)
    If[d0KM > d1KM + d2KM,
        aDDB = 0,
        (* More complex calculation needed here *)
        aDDB = Max[0, 20*Log10[(d1KM + d2KM)/d0KM]]  (* Placeholder *)
    ];

    aDDB
]

(* Line of Sight calculation *)
LineOfSight[path_, term1_, term2_, losParams_, fMHz_, aDMLDB_, p_, dKM_, pol_] := Module[
    {result, kLOS},

    (* Placeholder for LOS calculations *)
    result = <||>;
    kLOS = 0; (* Placeholder *)

    {result, kLOS}
]

(* Troposcatter calculation *)
Troposcatter[path_, term1_, term2_, dKM_, fMHz_] := Module[
    {tropo},

    (* Placeholder for troposcatter calculations *)
    tropo = <|
        "dSKM" -> Max[0, dKM - term1["dRKM"] - term2["dRKM"]],
        "hVKM" -> 1.0, (* Placeholder *)
        "thetaS" -> 0.01, (* Placeholder *)
        "aSDB" -> 0 (* Placeholder *)
    |>;
    
    tropo
]

(* Transhorizon Search *)
TranshorizonSearch[path_, term1_, term2_, fMHz_, aDMLDB_, Md_, aD0_] := Module[
    {dCrxKM, case, warnings},
    
    (* Placeholder for transhorizon search *)
    dCrxKM = path["dMLKM"] + 100; (* Placeholder *)
    case = 1; (* Placeholder *)
    warnings = {}; (* Placeholder *)
    
    {dCrxKM, case, warnings}
]

(* Linear interpolation function *)
LinearInterpolation[x1_, y1_, x2_, y2_, x_] := Module[
    {result},
    If[x2 == x1,
        result = y1,
        result = y1 + (y2 - y1)*(x - x1)/(x2 - x1)
    ];
    result
]

(* Inverse Complementary Cumulative Distribution Function *)
InverseComplementaryCumulativeDistributionFunction[q_] := Module[
    {result},
    (* Simplified approximation - in real implementation this would use more precise formula *)
    result = Sqrt[2]*InverseErfc[2*q/100];
    result
]

(* Find K for Ypi at 99 percent *)
FindKForYpiAt99Percent[yPi99DB_] := Module[
    {result},
    (* Placeholder for finding K value *)
    result = 0; (* Placeholder *)
    result
]

(* Nakagami-Rice distribution *)
NakagamiRice[K_, q_] := Module[
    {result, KIndex, KLower, KUpper, KLowerIdx, KUpperIdx, 
     qIndex, qLower, qUpper, qLowerIdx, qUpperIdx, 
     val1, val2, val3, val4, interpolatedVal},
    
    (* Find the K index *)
    KIndex = Round[(K + 40)/5] + 1; (* Assuming K values from -40 to 25 in steps of 5 *)
    KLowerIdx = Max[1, Min[Length[NakagamiRiceCurves], Floor[KIndex]]];
    KUpperIdx = Max[1, Min[Length[NakagamiRiceCurves], Ceiling[KIndex]]];
    
    (* Find the q index *)
    qIndex = Position[PValues, Nearest[PValues, q][[1]]][[1, 1]];
    qLowerIdx = Max[1, Min[Length[PValues], Floor[qIndex]]];
    qUpperIdx = Max[1, Min[Length[PValues], Ceiling[qIndex]]];
    
    (* Get the four corner values for bilinear interpolation *)
    val1 = NakagamiRiceCurves[[KLowerIdx, qLowerIdx]]; (* Lower K, lower q *)
    val2 = NakagamiRiceCurves[[KLowerIdx, qUpperIdx]]; (* Lower K, upper q *)
    val3 = NakagamiRiceCurves[[KUpperIdx, qLowerIdx]]; (* Upper K, lower q *)
    val4 = NakagamiRiceCurves[[KUpperIdx, qUpperIdx]]; (* Upper K, upper q *)
    
    (* Perform bilinear interpolation *)
    If[KLowerIdx == KUpperIdx && qLowerIdx == qUpperIdx,
        result = val1,
        If[KLowerIdx == KUpperIdx,
            result = LinearInterpolation[PValues[[qLowerIdx]], val1, PValues[[qUpperIdx]], val2, q],
            If[qLowerIdx == qUpperIdx,
                (* Interpolate in K direction *)
                KLower = -40 + (KLowerIdx-1)*5;
                KUpper = -40 + (KUpperIdx-1)*5;
                result = LinearInterpolation[KLower, val1, KUpper, val3, K],
                (* Bilinear interpolation *)
                KLower = -40 + (KLowerIdx-1)*5;
                KUpper = -40 + (KUpperIdx-1)*5;
                val1Interp = LinearInterpolation[PValues[[qLowerIdx]], val1, PValues[[qUpperIdx]], val2, q];
                val2Interp = LinearInterpolation[PValues[[qLowerIdx]], val3, PValues[[qUpperIdx]], val4, q];
                result = LinearInterpolation[KLower, val1Interp, KUpper, val2Interp, K]
            ]
        ]
    ];
    
    result
]

(* Combine distributions *)
CombineDistributions[aM_, aI_, bM_, bI_, p_] := Module[
    {result},
    (* Simplified combination formula *)
    result = aM + bM + (aI - aM)*(bI - bM)/Max[1, Sqrt[(aI - aM)^2 + (bI - bM)^2]];
    result
]

(* Long-term variability *)
LongTermVariability[dR1KM_, dR2KM_, dKM_, fMHz_, timePercentage_, fThetaH_, pL_] := Module[
    {yEDB, aY},

    (* Simplified calculation - in real implementation this would use more complex formula *)
    yEDB = 0.1*(dKM - dR1KM - dR2KM); (* Placeholder *)
    aY = 0; (* Placeholder *)
    
    {yEDB, aY}
]

(* Distance function for smooth earth diffraction *)
DistanceFunction[xKM_] := Module[
    {result},
    result = 0.05751*xKM - 10.0*Log10[xKM];
    result
]

(* Height function for smooth earth diffraction *)
HeightFunction[xKM_, K_] := Module[
    {result, yDB, gXDB, xTKM},
    
    yDB = 40.0*Log10[xKM] - 117.0;  (* [FAA-ES-83-3, Equ 73] *)
    gXDB = DistanceFunction[xKM];  (* [Vogler 1964, Equ 13] *)
    
    If[xKM <= 200.0,
        xTKM = 450 / (-Log10[K])^3;  (* [Eqn 109] *)
        If[xKM < xTKM,
            result = yDB,
            result = gXDB
        ],
        result = gXDB
    ];
    
    result
]

(* Smooth Earth Diffraction calculation *)
SmoothEarthDiffraction[d1KM_, d2KM_, fMHz_, d0KM_, polarization_] := Module[
    {aDDB, aD1DB, aD2DB, psi1, psi2, kEff, epsilonEff, muEff},
    
    (* Calculate psi parameters *)
    psi1 = Sqrt[d0KM/(d1KM + d2KM)] * Sqrt[fMHz/50];  (* Simplified *)
    psi2 = Sqrt[d0KM/(d1KM + d2KM)] * Sqrt[fMHz/50];  (* Simplified *)
    
    (* Calculate diffraction loss for each terminal *)
    aD1DB = Max[0, DistanceFunction[psi1]];
    aD2DB = Max[0, DistanceFunction[psi2]];
    
    (* Combine losses *)
    aDDB = Max[aD1DB, aD2DB];
    
    aDDB
]

(* Reflection coefficients *)
ReflectionCoefficients[psi_, fMHz_, polarization_] := Module[
    {rG, phiG, n, sinPsi, cosPsi, z, rPerp, rPar},
    
    (* Simplified reflection coefficient calculation *)
    n = Sqrt[epsilonR - I*(18*sigma/fMHz)];  (* Complex refractive index *)
    sinPsi = Sin[psi];
    cosPsi = Cos[psi];
    
    If[polarization == Horizontal,
        z = n*Cos[psi];
        rPerp = (cosPsi - z)/(cosPsi + z);
        rG = Abs[rPerp]^2,
        (* Vertical polarization *)
        z = (n^2*Cos[psi])/n;
        rPar = (cosPsi - z)/(cosPsi + z);
        rG = Abs[rPar]^2
    ];
    
    (* Phase of reflection coefficient *)
    phiG = Arg[rPerp]; (* Using perp for both as simplification *)
    
    {rG, phiG}
]

(* Ray optics calculation *)
RayOptics[terminal1_, terminal2_, psi_, losParams_] := Module[
    {result},
    
    (* Placeholder for ray optics calculations *)
    result = <||>;
    
    result
]

(* Find psi at distance *)
FindPsiAtDistance[dKM_, path_, terminal1_, terminal2_] := Module[
    {psi, deltaPsi, dPsiKM},
    
    If[dKM == 0,
        psi = PiValue/2,
        psi = PiValue/2;
        deltaPsi = -PiValue/4;
        
        While[Abs[dPsiKM - dKM] > 0.001,
            psi = psi + deltaPsi;
            dPsiKM = terminal1["dRKM"]*Cos[psi] + terminal2["dRKM"]*Cos[psi]; (* Simplified *)
            
            If[dPsiKM > dKM,
                deltaPsi = Abs[deltaPsi]/2,
                deltaPsi = -Abs[deltaPsi]/2
            ];
        ]
    ];
    
    psi
]

(* Line of sight calculation *)
LineOfSight[path_, terminal1_, terminal2_, losParams_, fMHz_, aDMLDB_, p_, dKM_, polarization_] := Module[
    {result, kLOS, psi},
    
    (* Find the appropriate psi angle *)
    psi = FindPsiAtDistance[dKM, path, terminal1, terminal2];
    
    (* Calculate kLOS *)
    kLOS = 10; (* Placeholder - in real implementation this would be calculated *)
    
    result = <||>;
    
    {result, kLOS}
]

(* Troposcatter calculation *)
Troposcatter[path_, terminal1_, terminal2_, dKM_, fMHz_] := Module[
    {tropo, dSKM, dZKM, aM, dN, gammaEKM, zAKM, zBKM, hVKM, thetaS, aSDB},
    
    dSKM = Max[0, dKM - terminal1["dRKM"] - terminal2["dRKM"]];  (* [Eqn 11-2] *)
    
    If[dSKM <= 0.0,
        tropo = <|
            "dSKM" -> 0.0,
            "dZKM" -> 0.0,
            "hVKM" -> 0.0,
            "thetaS" -> 0.0,
            "aSDB" -> 0.0
        |>,
        dZKM = 0.5*dSKM;  (* [Eqn 11-6] *)
        aM = 1/a0Km;  (* [Eqn 11-7] *)
        dN = aM - (1.0/aeKm);  (* [Eqn 11-8] *)
        gammaEKM = (Ns*10^(-6))/dN;  (* [Eqn 11-9] *)
        
        zAKM = 1.0/(2*aeKm) * (dZKM/2)^2;  (* [Eqn 11-10] *)
        zBKM = 1.0/(2*aeKm) * dZKM^2;  (* [Eqn 11-11] *)
        
        hVKM = Max[zAKM, zBKM];  (* Simplified *)
        thetaS = 2*ArcTan[hVKM/dZKM];  (* Simplified *)
        
        (* Calculate troposcatter loss *)
        aSDB = 100 + 25*Log10[dSKM] - 20*Log10[fMHz/1000];  (* Simplified *)
        
        tropo = <|
            "dSKM" -> dSKM,
            "dZKM" -> dZKM,
            "hVKM" -> hVKM,
            "thetaS" -> thetaS,
            "aSDB" -> aSDB
        |>
    ];
    
    tropo
]

(* Transhorizon search *)
TranshorizonSearch[path_, terminal1_, terminal2_, fMHz_, aDMLDB_, Md_, aD0_] := Module[
    {dCrxKM, case, warnings, dTest, aDTest, tropoTest, aSTest, found},
    
    (* Search for crossover point *)
    dTest = path["dMLKM"];
    found = False;
    case = 1;  (* Default case *)
    warnings = {};
    
    While[dTest < path["dMLKM"] + 500 && !found,
        dTest = dTest + 1;
        aDTest = Md*dTest + aD0;
        tropoTest = Troposcatter[path, terminal1, terminal2, dTest, fMHz];
        aSTest = tropoTest["aSDB"];
        
        If[aSTest <= aDTest,
            dCrxKM = dTest;
            found = True;
        ]
    ];
    
    If[!found, dCrxKM = path["dMLKM"] + 100];
    
    {dCrxKM, case, warnings}
]

(* Main P528 function *)
P528[dKM_, h1Meter_, h2Meter_, fMHz_, polarization_, timePercent_] := Module[
    {valid, warnings, result, h1KM, h2KM, terminal1, terminal2, path, 
     dMLKM, d3KM, a3DB, a4DB, Md, aD0, aDMLDB, dDKM,
     kLOS, dCrxKM, case, aDDB, tropo, aTDB, aFSDB, aADB,
     yEDB, yE50DB, kTDB, angle, yPi50DB, yPiDB, yTotalDB,
     propagationMode, fThetaH, angleVar, yTotalResult},

    (* Validate inputs *)
    {valid, warnings} = P528ValidateInputs[dKM, h1Meter, h2Meter, fMHz, polarization, timePercent];
    If[!valid, Return[<|"Error" -> "Invalid inputs", "Warnings" -> warnings|>]];
    
    (* Convert heights to km *)
    h1KM = h1Meter/1000;
    h2KM = h2Meter/1000;

    (* Compute terminal geometries *)
    terminal1 = TerminalGeometry[fMHz, h1KM];
    terminal2 = TerminalGeometry[fMHz, h2KM];

    (* Step 2: Maximum line-of-sight distance *)
    dMLKM = terminal1["dRKM"] + terminal2["dRKM"];
    path = <|"dMLKM" -> dMLKM|>;

    (* Steps 3.1-3.4: Smooth earth diffraction line calculations *)
    d3KM = dMLKM + 0.5*(a0Km^2/fMHz)^(Third);  (* [Eqn 3-2] *)
    d4KM = dMLKM + 1.5*(a0Km^2/fMHz)^(Third);  (* [Eqn 3-3] *)

    a3DB = SmoothEarthDiffraction[terminal1["dRKM"], terminal2["dRKM"], fMHz, d3KM, polarization];
    a4DB = SmoothEarthDiffraction[terminal1["dRKM"], terminal2["dRKM"], fMHz, d4KM, polarization];

    Md = (a4DB - a3DB)/(d4KM - d3KM);  (* [Eqn 3-4] *)
    aD0 = a4DB - Md*d4KM;  (* [Eqn 3-5] *)
    aDMLDB = Md*path["dMLKM"] + aD0;  (* [Eqn 3-6] *)
    dDKM = -aD0/Md;  (* [Eqn 3-7] *)

    (* Step 4: Check if path is in LOS range *)
    If[dMLKM - dKM > 0.001,
        (* Line of sight case *)
        {result, kLOS} = LineOfSight[path, terminal1, terminal2, <||>, fMHz, -aDMLDB, timePercent, dKM, polarization];
        propagationMode = ModeLOS;

        (* Calculate free space loss *)
        aFSDB = 20*Log10[fMHz] + 20*Log10[dKM] + 32.45;

        (* Calculate atmospheric absorption *)
        aADB = terminal1["aADB"] + terminal2["aADB"];

        (* Calculate total loss for LOS *)
        result = <|
            "propagationMode" -> propagationMode,
            "warnings" -> warnings,
            "dKM" -> dKM,
            "aDB" -> aFSDB + aADB - aDMLDB,  (* aDMLDB is negative in LOS *)
            "aFSDB" -> aFSDB,
            "aADB" -> aADB,
            "thetaH1Rad" -> -terminal1["thetaRad"]
        |>;
    ,
        (* Trans-horizon case *)
        (* Get kLOS for 50% time *)
        {result, kLOS} = LineOfSight[path, terminal1, terminal2, <||>, fMHz, -aDMLDB, 50, dMLKM - 1, polarization];

        (* Step 6: Transhorizon search *)
        {dCrxKM, case, warnings} = TranshorizonSearch[path, terminal1, terminal2, fMHz, aDMLDB, Md, aD0];

        (* Step 7: Compute terrain attenuation *)
        aDDB = Md*dKM + aD0;  (* [Eqn 3-14] *)
        tropo = Troposcatter[path, terminal1, terminal2, dKM, fMHz];

        (* Determine propagation mode and attenuation *)
        Which[
            dKM < dCrxKM,
            aTDB = aDDB;
            propagationMode = ModeDiffraction;
            ,
            case == 1,
            If[tropo["aSDB"] <= aDDB,
                aTDB = tropo["aSDB"];
                propagationMode = ModeScattering;
                ,
                aTDB = aDDB;
                propagationMode = ModeDiffraction;
            ],
            True,
            aTDB = tropo["aSDB"];
            propagationMode = ModeScattering;
        ];

        (* Compute variability *)
        fThetaH = 1;  (* Unity for transhorizon paths *)

        (* Compute the 50% and p% of the long-term variability distribution *)
        {yEDB, _} = LongTermVariability[terminal1["dRKM"], terminal2["dRKM"], dKM, fMHz, timePercent, fThetaH, -aTDB];
        {yE50DB, _} = LongTermVariability[terminal1["dRKM"], terminal2["dRKM"], dKM, fMHz, 50, fThetaH, -aTDB];

        (* Compute the 50% and p% of the Nakagami-Rice distribution *)
        angle = 0.02617993878;  (* 1.5 deg *)
        kTDB = 0;
        If[tropo["thetaS"] >= angle,  (* thetaS > 1.5 deg *)
            kTDB = 20,
            If[tropo["thetaS"] <= 0.0,
                kTDB = kLOS,
                kTDB = (tropo["thetaS"]*(20.0 - kTDB)/angle) + kTDB
            ]
        ];

        yPi50DB = 0.0;  (* zero mean *)
        yPiDB = NakagamiRice[kTDB, timePercent];

        (* Combine the long-term and Nakagami-Rice distributions *)
        yTotalDB = CombineDistributions[yE50DB, yEDB, yPi50DB, yPiDB, timePercent];

        (* Atmospheric absorption for transhorizon path *)
        aADB = terminal1["aADB"] + terminal2["aADB"] + 2*0.01;  (* Placeholder *)

        (* Compute free-space loss *)
        rFSKM = terminal1["aKM"] + terminal2["aKM"] + 2*1.0;  (* Placeholder *)
        aFSDB = 20*Log10[fMHz] + 20*Log10[rFSKM] + 32.45;  (* [Eqn 3-19] *)

        (* Final result *)
        result = <|
            "propagationMode" -> propagationMode,
            "warnings" -> warnings,
            "dKM" -> dKM,
            "aDB" -> aFSDB + aADB + aTDB - yTotalDB,  (* [Eqn 3-20] *)
            "aFSDB" -> aFSDB,
            "aADB" -> aADB,
            "thetaH1Rad" -> -terminal1["thetaRad"]
        |>;
    ];

    result
]

End[]
EndPackage[]