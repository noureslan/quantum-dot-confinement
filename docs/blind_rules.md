# Blind test: rules written before opening Table S2

The data are in Supplementary Table S2 of Tiwari and Fedin (2026). It lists five dots with a different surface coating (myristate). The main text already gives the energies of the first and last (2.47 and 1.99 eV), so only the three between them count as unseen.

Nobody in this project has opened the table when this file is saved. The predictions are in `results/blind_predictions.csv`: all four models, three sets of constants, diameters from 1.5 to 8.0 nm. They use permittivity 9.7, hole mass 0.53, gap 1.74 eV and full electrostatics.

Size: the mass-spectrometry diameter if the table gives one, otherwise the microscope diameter.

| Test, on the three unseen dots | Pass line | Expected |
| --- | --- | --- |
| B1. The simple model is too high | For every dot, in all three sets | Pass |
| B2. The wall fits better than the growing mass | Average error at least 0.03 eV smaller, in all three sets | Pass |
| B3. Nothing clearly beats both repairs together | No other model has an average error smaller by 0.03 eV or more, in all three sets | Pass |
| B4. All models are too steep | Every model's power is more than 0.2 above the measured one, in all three sets | Pass. Cannot be tested if the largest dot is less than 1.3 times the smallest |

If a set cannot hold the electron in one of the dots, that set is reported as "cannot be tested".

Results for all five dots are shown beside these, but do not count.
