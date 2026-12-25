# Acoustic Echo Canceller in MATLAB

### Sampling & Anti-Aliasing · Room-Channel Modeling · Least-Squares Estimation · Double-Talk & Retraining

*A six-phase MATLAB project (Q1–Q43) that builds an acoustic echo canceller from the ground up: first the signal chain (sampling, filters, ADC/DAC, AGC), then the room, then estimating and cancelling its echo — and finally surviving double-talk and a room change.*

![MATLAB](https://img.shields.io/badge/MATLAB-R2025b-orange) ![DSP](https://img.shields.io/badge/DSP-Echo%20Cancellation-blue) ![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)

**Phases** · **Headline Results** · **Repository Structure** · **Running It** · **Report**

---

## Phases

| Phase | Questions | What it does |
| --- | --- | --- |
| 0 | Q1–Q6 | Signal basics: spectra, energy, interpolation on the fine grid |
| 1 | Q7–Q16 | Sampling chain: anti-aliasing filters (Butterworth vs elliptic), ADC/DAC images, AGC + quantisation SNR, delay |
| 2 | Q17–Q23 | Room channel: two-path comb response, frequency responses, howling threshold (`gcrit = −2.34 dB`, howling at 845.7 Hz) |
| 3 | Q24–Q30 | Channel equivalence on the fine grid (difference −283.57 dB at N=2048), ERL/ENR, grid convergence |
| 4 | Q31–Q37 | Least-squares channel estimation: misalignment −44.73 dB, overfitting and regularisation (train-vs-new ERLE gap 12.13 dB at M=1.5N) |
| 5 | Q38–Q43 | Full canceller: double-talk, room-change retraining, ERLE 29.81 dB at BA=14 |

Each phase is one self-contained script in [`src/`](src/) (`phase0.m` … `phase5.m`) with its helper functions included.

| Butterworth vs elliptic | DAC images (PSD) |
| --- | --- |
| ![Butter vs ellip](results/figures/q11_butter_vs_ellip.png) | ![DAC PSD](results/figures/q13_dac_psd_images.png) |

| Overfitting | Double-talk |
| --- | --- |
| ![Overfitting](results/figures/q35_overfitting.png) | ![Double-talk](results/figures/q39_double_talk_comparison.png) |

More result figures are in [`results/figures/`](results/figures/).

---

## Repository Structure

```
Echo-Canceller-MATLAB/
├── README.md
├── LICENSE
├── src/          # phase0.m … phase5.m (self-contained)
├── data/         # room_A.txt, room_B.txt (room impulse responses)
├── results/
│   └── figures/  # Key result plots per phase
└── docs/
    ├── Echo_Canceller_Report_Phases_0_to_5.pdf
    ├── Echo_Canceller_Report_LaTeX_Source.zip
    └── concept_videos.md
```

## Running it

The scripts expect the two provided speech files `ResearcherA.wav` and `ResearcherB.wav` (36 MB each, course-provided, not included here) and the room files from [`data/`](data/) in the working folder. Copy `room_A.txt`/`room_B.txt` next to the phase script you run, add the two WAVs, then run e.g. `phase1` in MATLAB. Figures and audio outputs are written by the scripts as they run.

## Report

The full 50-page report (Phases 0–5, Q1–Q43, native LaTeX equations) is in [`docs/Echo_Canceller_Report_Phases_0_to_5.pdf`](docs/Echo_Canceller_Report_Phases_0_to_5.pdf), with its editable LaTeX source in the zip beside it. A curated concept-video list per phase is in [`docs/concept_videos.md`](docs/concept_videos.md).

*Supervised by Dr. Mohammed Abdelghany & Dr. Michael Melek.*

## License

MIT — see [`LICENSE`](LICENSE).

---
## Mohamed Mostafa Nasr
Electronics & Communications Engineering student working across Analog IC Design, Verilog/RTL, DSP, Embedded/IoT, and AI.
- GitHub: [github.com/MMNT-ai](https://github.com/MMNT-ai)
- LinkedIn: [linkedin.com/in/mohamed-mostafa-0b732234a](https://www.linkedin.com/in/mohamed-mostafa-0b732234a)
