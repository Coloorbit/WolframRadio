# WolframRadio
A Wolfram Mathematica implementation of Radio Wave Propagation calculation methods   

## ITU-R P.528-5 Implementation

This package provides a complete implementation of the ITU-R P.528-5 recommendation for predicting basic transmission loss in the frequency range 100-30,000 MHz for aeronautical services.

### Features

- Line-of-sight (LOS) propagation calculations
- Diffraction over smooth earth
- Troposcatter propagation
- Atmospheric absorption
- Free space path loss
- Polarization effects (horizontal and vertical)
- Time percentage variability

### Usage

The package provides the main function `P528[dKM, h1Meter, h2Meter, fMHz, polarization, timePercent]` where:

- `dKM`: Great circle path distance between terminals (km)
- `h1Meter`: Height of the low terminal (meters)
- `h2Meter`: Height of the high terminal (meters)
- `fMHz`: Frequency (MHz)
- `polarization`: POLARIZATION_HORIZONTAL for horizontal, POLARIZATION_VERTICAL for vertical
- `timePercent`: Time percentage (1-99%)

### Example

```mathematica
Needs["WolframRadio`ITUROP528`"]

(* Example: 15 km path, 10m and 1000m terminals, 500 MHz, horizontal polarization, 50% time *)
result = P528[15.0, 10.0, 1000.0, 500.0, POLARIZATION_HORIZONTAL, 50.0]
```

### Constants

- `MODE_NOT_SET = 0`
- `MODE_LOS = 1`
- `MODE_DIFFRACTION = 2`
- `MODE_SCATTERING = 3`
- `POLARIZATION_HORIZONTAL = 0`
- `POLARIZATION_VERTICAL = 1`

### Reference

This implementation follows the U.S. Reference Software Implementation of Recommendation ITU-R P.528-5, available at: https://github.com/NTIA/p528
