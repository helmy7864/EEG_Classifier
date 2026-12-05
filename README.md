# EEG Seizure Classifier (MATLAB)

![MATLAB](https://img.shields.io/badge/MATLAB-R2021b%2B-0076A8)
![Dataset](https://img.shields.io/badge/data-CHB--MIT-blue)
![License](https://img.shields.io/badge/license-MIT-green)

Detects epileptic seizures in short EEG segments. Each segment is turned into a **spectrogram image** with the short-time Fourier transform (STFT), and the images are classified as *seizure* or *seizure-free* using features from a pretrained **ResNet-50** and a linear classifier.

## How it works

```mermaid
flowchart LR
    A[CHB-MIT EEG<br/>256 Hz, 29 channels] --> B[60 Hz notch filter]
    B --> C[Split into seizure<br/>and free parts]
    C --> D[Average selected<br/>channels]
    D --> E[STFT spectrogram<br/>saved as an image]
    E --> F[ResNet-50<br/>fc1000 features]
    F --> G[Linear classifier<br/>seizure / free]
```

1. **Preprocessing** (`Main.m`): remove the 60 Hz power-line noise with an IIR notch filter (`Hz_60_Filter.m`) and cut each recording into seizure and seizure-free parts using the annotated seizure times.
2. **Spectrograms**: average a few channels, compute the STFT and save the magnitude as a colour image. The script builds one dataset per combination of window type (rectangular, triangular, Hamming), window length (256, 512), FFT size and overlap.
3. **Classification** (`Classification.m`): extract features with ResNet-50, train a linear one-vs-all classifier (`fitcecoc`) and report the mean per-class accuracy.

## Results

Training data: patient 12, records 29, 27, 09 and 10. Accuracies are on held-out spectrograms.

| Setting | Option | Accuracy |
|---|---|---|
| Window type | Rectangular | 0.958 |
| | Triangular | 0.966 |
| | **Hamming** | **0.986** |
| Window length | 256 | 0.983 |
| | 512 | 0.971 |
| FFT size | 256 | 0.984 |
| | 512 | 0.978 |
| Overlap | With overlap | 0.980 |
| | Without overlap | 0.973 |
| Channels | Average of 3 neighbouring channels (best combination) | **0.996** |

The Hamming window, shorter windows, overlap and averaging three channels all helped. A larger FFT size spreads the energy over more frequency bins and made the seizure patterns harder to recognise.

## Data

The recordings come from the [CHB-MIT Scalp EEG Database](https://physionet.org/content/chbmit/1.0.0/) on PhysioNet and are not included in this repository.

1. Download the records you need (for example `chb12_29.edf` and `chb12_32.edf`).
2. Load each EDF file in MATLAB and save the signal matrix, one column per channel, as a variable named `data` in `src/chb12_29_data.mat` and `src/chb12_32_data.mat`. `importfile.m` reads these files.

## Running it

In MATLAB, open the `src/` folder, then:

1. Run `Main.m`. It writes the spectrogram images into `src/dataSet/<setting>Free` and `src/dataSet/<setting>Seziure`.
2. Copy the folders of the setting you want to test into `src/rect/Free` and `src/rect/Seziure` (training) and `src/Test/Free` and `src/Test/Seziure` (testing on another record).
3. Run `Classification.m`. It prints the validation accuracy, then the accuracy on the `Test` folder.

Requires the Signal Processing, DSP System, Deep Learning and Statistics and Machine Learning toolboxes, plus the ResNet-50 support package.

## Fixes in this version

These fixes are in `src/`. They have not been re-run because MATLAB was not available.

- The second evaluation in `Classification.m` read images from the training folder (`rootFolder`) instead of the `Test` folder, so it did not measure accuracy on unseen data.
- `Main.m` saved images to absolute paths on the original author's computer. It now uses `dataSet/` next to the script and creates the folders.

## Project structure

```text
src/             plain MATLAB code (run from here)
  Main.m           preprocessing and spectrogram datasets
  Classification.m ResNet-50 features and linear classifier
  Hz_60_Filter.m   60 Hz notch filter (Hz_60_Filter.fda is its filterDesigner session)
  get_part.m       cut seconds a..b out of a recording
  get_window.m     rectangular, triangular, Hamming or Blackman window
  importfile.m     load a saved recording
  plot_fft.m       plot a magnitude spectrum
live_scripts/    the original MATLAB live script (.mlx) with its figures
```

## License

[MIT](LICENSE) © Mohamed Helmy ElMalkh
