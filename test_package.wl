(* Test file to check if the package loads correctly *)
Needs["WolframRadio`ITUROP528`"]

(* Test basic functionality with sample inputs *)
Print["Testing P528 implementation..."];
result = P528[15.0, 10.0, 1000.0, 500.0, 0, 50.0];
Print["Result: ", result];

(* Test case 2: Different parameters *)
result2 = P528[100.0, 100.0, 15000.0, 3600.0, 0, 90.0];
Print["Test 2 result: ", result2];

(* Test case 3: Vertical polarization *)
result3 = P528[1500.0, 15.0, 10000.0, 5700.0, 1, 10.0];
Print["Test 3 result: ", result3];

(* Test validation function *)
validation = P528ValidateInputs[15.0, 10.0, 1000.0, 500.0, 0, 50.0];
Print["Validation result: ", validation];