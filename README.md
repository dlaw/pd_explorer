# PD explorer

Visualize the fundamental tradeoffs of feedback control using a real-time filter designer.

Try it on the web: <https://dlaw.github.io/pd_explorer/>

## Problem statement

Feedback control is defined by three distinct frequency regimes. In the low-frequency regime, we want large open-loop gain, which results in good closed-loop tracking performance. In the middle-frequency regime, we want consistent phase margin as the open-loop gain crosses through unity, which results in closed-loop stability. In the high-frequency regime, we want small open-loop gain, which results in good noise rejection.

These constraints are often addressed by tuning a PD controller: proportional term for low-frequency, derivative term for middle-frequency, and an ad-hoc (explicit or implicit) low-pass filter for high-frequency. In contrast, this program computes an exact optimal finite-impulse-response controller, including the time delay for evaluation of the filter.

## Constraints

In the low-frequency regime, we require the frequency response to have real part greater than one. In the middle-frequency regime, we require the frequency response to have positive phase above a settable threshold. In the high-frequency regime, we set a ceiling on the magnitude of the frequency response and attempt to minimize the total energy.

## Fundamental tradeoffs

We want high gain at low frequencies and low gain at high frequencies. Unfortunately, the Bode gain-phase relationship says that positive phase in the middle frequencies can only be attained if the gain at high frequencies is _higher_ than the gain at low frequencies. This tool allows you to explore the tradeoff in real time by adjusting the bandwidth and phase requirement for the middle-frequency regime, and observing the resulting high-frequency gain. The solid line shows the best attainable FIR filter of the specified length, and the dotted line shows the best attainable FIR filter of any length.

## AI disclosure

This README document was written by the author with no AI assistance. The toolkit selection (eframe + clarabel), constraint formulation, optimization algorithm (frequency exchange method on convex constraints), and GUI layout were conceived by the author.

The implementation is entirely written by AI. Although the author has substantially steered the direction of the AI through numerous revisions, the generated code and documentation have not been completely reviewed. The AI has already been caught making several serious math errors.
