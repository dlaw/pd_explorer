# PD explorer

Visualize the fundamental tradeoffs of feedback control using a real-time filter designer.

## Problem statement

Feedback control is defined by three distinct frequency regimes. In the low-frequency regime, we want large open-loop gain, which results in good closed-loop tracking performance. In the middle-frequency regime, we want consistent phase margin as the cpen-loop gain crosses through unity, which results in closed-loop stability. In the high-frequency regime, we want small open-loop gain, which results in good noise rejection.

These constraints are often addressed by tuning a PD controller: proportional term for low-frequency, derivative term for middle-frequency, and an ad-hoc (explicit or implicit) low-pass filter for high-frequency. In contrast, this program computes an exact optimal controller with a finite impulse response.

## AI disclosure

This README document was written by the author with no AI assistance.
The toolkit selection (eframe + clarabel), constraint formulation, optimization algorithm (frequency exchange method on convex constraints), and GUI layout were conceived by the author.

The implementation is entirely written by AI. Although the author has substantially steered the direction of the AI through numerous revisions, the generated code and documentation have not been reviewed.
