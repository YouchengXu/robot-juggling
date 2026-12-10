# Robot juggling

DESE71019 Modelling and Simulation coursework, Imperial College London, 2026.

A ball bouncing on a paddle that a robot arm moves up and down. As the paddle shakes harder, the steady bounce splits into period 2 and then turns chaotic. A real arm, with finite bandwidth and an acceleration limit, changes where the bounce breaks. Feedback with sensing delay and small kicks at impact pull the chaotic bounce back to period 1.

- `model.nb`: Wolfram notebook (Mathematica 15), about 15 minutes to evaluate. Sections 1 to 5 and 7 follow the report; Section 6 previews delayed feedback, and Sections 8 to 10 cover chaos control, the Markov chain and the servo arm.
- `figures/`: figures exported by the notebook.
- `extra/report_figs.wl`: phase portraits and time series. `wolframscript -file extra/report_figs.wl figures`
- `extra/report_checks.wl`: exact period-doubling boundary, fixed points with one bounce every n cycles, drop time without feedback. `wolframscript -file extra/report_checks.wl`
- `report/`: LaTeX source of the report.

Open `model.nb` and go to Section 11 to drag γ and switch between the sine paddle and the two acceleration-limited arms.

![Sine paddle against the 0.9 g arm at gamma = 5](figures/juggling_gamma5.gif)

![Bifurcation diagram and Lyapunov exponent](figures/bifurcation_lyapunov.png)

![Phase portraits](figures/phase_portraits.png)

![Paddle acceleration of three arms](figures/arm_waveform.png)

![Bifurcation diagrams for three arms](figures/arm_bifurcation.png)

![Stable feedback gain against sensing delay](figures/delay_stability.png)
