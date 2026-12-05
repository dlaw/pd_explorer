# PD explorer

Visualize the fundamental tradeoffs of feedback control using a real-time filter designer.

Try it on the web: <https://dlaw.github.io/pd_explorer/>

## Problem statement

Feedback control is defined by three distinct frequency regimes. In the low-frequency regime, we want large open-loop gain, which results in good closed-loop tracking performance. In the middle-frequency regime, we want consistent phase margin as the open-loop gain crosses through unity, which results in closed-loop stability. In the high-frequency regime, we want small open-loop gain, which results in good noise rejection.

These constraints are often addressed by tuning a PD controller: proportional term for low-frequency, derivative term for middle-frequency, and an ad-hoc (explicit or implicit) low-pass filter for high-frequency. In contrast, this program computes an exact optimal finite-impulse-response controller, including the time delay for evaluation of the filter.

## Constraints

In the low-frequency regime, we require the frequency response to have real part greater than one. In the high-frequency regime, we set a ceiling on the magnitude of the frequency response and attempt to minimize the total energy. For the middle (crossover) frequencies, we require a minimum stability margin when interconnected with a passive plant whose gain limit falls off with the inverse square of the frequency. (Most systems with mass fall into this category.)

## Fundamental tradeoffs

We want high gain at low frequencies and low gain at high frequencies. Unfortunately, the Bode gain-phase relationship says that positive phase in the middle frequencies can only be attained if the gain at high frequencies is _higher_ than the gain at low frequencies. This tool allows you to explore the tradeoff in real time by adjusting the low-frequency bandwidth and middle-frequency phase requirements, and observing the resulting high-frequency gain. The solid line shows the best attainable FIR filter of the specified length, and the dotted line shows the best attainable FIR filter of any length.

## Graphical interpretation

Low frequencies: real part > 1, so gain will be > 1 and phase will be between -90 and +90.

Middle frequencies: The phase must remain above the top of the phase-margin gradient. Any gain is allowed (unless there is a gain ceiling set).

Middle to high transition: The phase and gain simultaneously transition through their gradients according to the mathematical definition of the stability margin.

High frequencies: The gain must remain below the gain-margin gradient. Any phase is allowed.

## AI disclosure

This README document was written by the author with no AI assistance. The toolkit selection, constraint formulation, and GUI layout were conceived by the author. The implementation is entirely written by AI. The original optimization algorithm was written by the author, but at this point the AI has completely replaced it with something else that's faster. Although the author has substantially steered the direction of the AI through numerous revisions, the generated code and documentation have not been completely reviewed. The AI has already been caught making several serious math errors, and you should have a healthy skepticism for any results that seem "off".
