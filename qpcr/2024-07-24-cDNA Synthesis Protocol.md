# cDNA Synthesis Protocol

> **Context.** This work was done in 2024 as part of an attempt to run qPCR on *Paenibacillus dendritiformis*. The qPCR did not work out and no qPCR data appears in the thesis. The protocol is kept as documentation in case the attempt is repeated.

Here we want to switch from RNA extraction to cDNA.
we used two kits to test the efficiency of each of them.
## Kits Used
1. [UltraScript® Reverse Transcriptase & cDNA Synthesis Kits by PCRBIOSYSTEMS](../pdf%20protocols/PB30.11-UltraScript-cDNA-Synthesis-Kit-Manual.pdf)

    [link to website](https://pcrbio.com/row/products/cdna-synthesis/ultrascript-reverse-transcriptase/)
    

2. [BIO-RAD's iScript cDNA Synthesis Kit](../pdf%20protocols/bio%20rad%20cnda%20syn%20kit%20protocol.pdf)

    [link to website](https://www.bio-rad.com/en-il/product/iscript-cdna-synthesis-kit?ID=M87EWZESH)

## Procedure

### Preparation
Prepare a PCR tube with a total volume of 20 µL:

a. **RNA extraction**:

- Each kit requires different ranges: 
    - PCRBIOSYSTEMS: 4.0 pg - 0.4 µL
    - BIO-RAD: 100 fg - 1 µg

For both kits, we use 400 ng. 

*This is the stage where we compare the concentrations, so it doesn't matter what concentration we got of the RNA, we will take 400 nanograms.

To calculate the volume from the RNA extraction, use the formula:

<p align="center">
  Volume (µL) = <sup>Desired amount (ng)</sup>&frasl;<sub>Concentration (ng/µL)</sub>
</p>

Given the RNA concentration in our case is ~ 80 ng/µL and the desired amount is 400 ng, the calculation is:

<p align="center">
  Volume (µL) = <sup>400 ng</sup>&frasl;<sub>80 ng/µL</sub> = 5 µL
</p>


    
b. **cDNA synthesis mix**:

- Both kits provide a 5x concentrated mix.
- Use 4 µL so it will be diluted at a final volume of 20 µL.

c. **Enzyme reverse transcriptase**:

- Add 1 µL.
- Contains RNase inhibitors, so add before the RNA extraction.

d. **UPW**:

- Add UPW to reach a final volume of 20 µL.


**Control for DNA contamination**:

- Prepare a control without reverse transcriptase.
- Instead, add UPW to match the volume (5 µL RNA extraction, 4 µL mix, 11 µL UPW).
- Note: If contamination is detected, further analysis (PCR or qPCR) will be needed to pinpoint the source.

### Incubation
- **UltraScript® Reverse Transcriptase & cDNA Synthesis Kits by PCRBIOSYSTEMS**:
    1. Incubate at 42 °C for 30 minutes.
    2. Incubate at 85 °C for 10 minutes to denature RTase.

- **BIO-RAD's iScript cDNA Synthesis Kit**:
    1. Incubate at 25 °C for 5 minutes.
    2. Incubate at 4 °C for 20 minutes.
    3. Incubate at 95 °C for 1 minute.
    4. Keep at 4 °C.

### Storage
- Store the cDNA test tubes at -20 °C until further experiments.

### concentration
The final concentration is 20 nanograms per microliter. For qPCR we need a concentration of 1 ng per microliter. Therefore, it must be mixed 20 times:
1. Transfer the contents of the test tube to a clean Eppendorf.
2. Add 380 microliters of UPW.

*It is recommended to return some water to the empty cDNA test, pipet a little and return to Eppendorf just to make sure we have collected all the cDNA.