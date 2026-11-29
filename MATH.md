# The mathematics of pd_explorer

pd_explorer designs digital filters that lead in phase across a chosen band, as the derivative term
of a PD controller does, while keeping unity gain at low frequency and adding as little noise as
possible. This note explains the mathematics in `src/design.rs`:

1. the optimization problem;
2. how it is solved for a finite number of taps;
3. how its infinite-tap limit is modelled;
4. the special functions that model needs.

**Notation.** A filter has real coefficients $h[0], h[1], \dots$ and a finite one has $N$ of them,
its taps. Its frequency response is

$$
H(\omega) = \sum_n h[n]e^{-j\omega n},
$$

where $\omega$ runs from 0 to $\pi$ radians per sample. The GUI shows frequency as a fraction of
Nyquist, $f = \omega/\pi$.

---

## 1. The design problem

A design is specified by:

* band edges $\omega_{lo} \le \omega_{hi}$, between 0 and $\pi$;
* a phase floor $\theta$, between 0 and $\pi/2$;
* an optional gain ceiling $H_{max} \gt 1$;
* a delay of $t_d \ge 0$ samples, which need not be a whole number.

The design minimizes the energy

$$
E = \sum_n h[n]^2
$$

subject to three constraints:

| constraint | where | condition |
|---|---|---|
| gain floor | $0 \le \omega \le \omega_{lo}$ | $\mathrm{Re}\thinspace H_d(\omega) \ge 1$ |
| phase floor | $\omega_{lo} \le \omega \le \omega_{hi}$ | $\mathrm{Im}\left(e^{-j\theta} H_d(\omega)\right) \ge 0$ |
| ceiling | all $\omega$ | $\lvert H(\omega)\rvert \le H_{max}$ |

Here $H_d(\omega) = e^{-j\omega t_d}H(\omega)$ is the response of the filter followed by the delay.
The two floors apply to $H_d$, so the filter must make up the delay's phase lag $\omega t_d$ with
extra lead. The ceiling is the same for both, since $|H_d| = |H|$.

By Parseval's theorem, $E$ is also the mean of $|H|^2$ over frequency, which is the filter's power
gain for white noise. So the design is the quietest causal filter that, after the delay, leads by at
least $\theta$ across the phase band and keeps an in-phase gain of at least 1 below it.

The rest of this note takes $t_d = 0$, so that $H_d = H$, and says where a delay changes anything.
The main change is that in a gain or phase constraint, tap $n$ contributes $e^{-j\omega(n + t_d)}$
instead of $e^{-j\omega n}$.

### 1.1 Why the problem is convex

* **Gain floor.** $\mathrm{Re}\thinspace H(\omega)$ is the sum of $h[n]\cos\omega n$ over the taps,
  which is linear in $h$. Each frequency gives one linear inequality.
* **Phase floor.** A phase of at least $\theta$ is not a convex condition, because phase wraps
  around. The condition in the table turns $H$ back by $\theta$ and asks that it lie in the upper
  half-plane, which is linear in $h$. It also allows phases up to $\theta + \pi$. A plain FIR
  optimum never goes near those, because lead costs energy.
* **Ceiling.** $|H| \le H_{max}$ is a second-order cone constraint.

All three are convex and the objective is a strictly convex quadratic, so the optimum is unique.

### 1.2 A quick infeasibility test

At $\omega_{lo}$ both floors apply. Of the points that satisfy both, the nearest to the origin is
the corner $H = \sec\theta\thinspace e^{j\theta}$, so every feasible filter has
$|H(\omega_{lo})| \ge \sec\theta$. A ceiling below $\sec\theta$ is therefore infeasible. Without a
phase band ($\omega_{hi} \lt \omega_{lo}$) the bound is $|H| \ge \mathrm{Re}\thinspace H \ge 1$.

A phase band that reaches Nyquist, $\omega_{hi} = \pi$, is infeasible too, for any number of taps
and any $\theta \gt 0$. The reason is how $H$ winds. Take a point $p$ on the real axis with
$0 \lt p \lt 1$, and follow $H(\omega)$ from $-\pi$ to $\pi$:

* It starts on the real axis, since $H(\pm\pi)$ is real. The phase floor's half-plane contains
  only the negative reals and 0, so it starts to the left of $p$.
* For negative $\omega$ it is the mirror image of its values for positive $\omega$. On the mirrored
  phase band that keeps it in the half-plane $\mathrm{Im}(e^{j\theta}H) \le 0$, which passes below
  $p$.
* On the gain band $\mathrm{Re}\thinspace H \ge 1$, to the right of $p$.
* On the phase band it returns to the real axis through the half-plane above $p$.

So the curve circles $p$ once, anticlockwise. But $H(\omega) - p$ is a polynomial of degree $N-1$
in $z = e^{j\omega}$ divided by $z^{N-1}$, so it circles the origin as many times as the polynomial
has zeros inside the unit circle, less $N-1$: never a positive number.

With a delay the half-planes turn with $\omega$, and the same count goes through for $H$ about the
origin. By Nyquist $H$ must have turned forward by at least $\theta + \pi t_d$, and it is real
there, so it has turned by at least half a turn. So with a delay the band is infeasible even at
$\theta = 0$, which without one is met by $H = 1$.

`design` tests both conditions first, because the iteration of §2 is slow to prove infeasibility.

---

## 2. Finite filters: an exchange method

Each constraint must hold at every frequency in its band, which is infinitely many inequalities (a
*semi-infinite* program). At the optimum only a few of them are active, that is, met exactly. The
**exchange method** finds those few:

1. Solve the problem with the constraints imposed at a sparse set of frequencies.
2. Evaluate every constraint on denser *check grids*. At each local maximum of the violation, add
   that frequency to the set.
3. Drop frequencies whose constraints are clearly slack.
4. Repeat until no check point is violated.

Designs are made at two levels. A **coarse** design is a quick one, made while a parameter is being
dragged in the GUI. A **fine** design is the final one, made when it is released. They differ in the
density of their check grids (§2.3), in how much violation they allow, and in how they refine a
peak (both §2.5).

### 2.1 The QP

With finitely many constraints the problem is a quadratic program (QP). The Clarabel solver takes it
in the form

$$
\min_x \tfrac12 x^\top P x \quad\text{subject to}\quad b - Ax \in \mathcal{K},
$$

with $x = h$ and $P = I$ for a plain FIR design. The cone $\mathcal{K}$ says what each row must
satisfy. Each constrained frequency contributes rows:

* **Gain point:** $\mathrm{Re}\thinspace H \ge 1$.
* **Phase point:** $\mathrm{Re}(e^{j(\pi/2-\theta)}H) \le 0$. This is the half-plane of §1.1,
  since $\mathrm{Re}(jz) = -\mathrm{Im}\thinspace z$. Designs with tails add a second row (§3.8).
* **Ceiling point:** $(H_{max}, \mathrm{Re}\thinspace H, \mathrm{Im}\thinspace H)$ lies in the second-order
  cone, which says $H_{max} \ge |H|$.

Clarabel is capped at 80 iterations. A healthy solve takes 10 to 40, and one still running at 80 is
stalling on a nearly singular problem. An `AlmostSolved` result is accepted, because the exchange
checks every design anyway.

### 2.2 A smaller QP by QR factorization

With $P = I$ the optimum is a combination of the constraint rows: the stationarity condition is
$h = -A^\top z$, where $z$ holds the multipliers. So factor $A^\top = QR$ by
Householder reflections, where $Q$ has orthonormal columns, one per row of $A$ but at most $N$.
Substituting $h = Qu$ gives

$$
\Vert h\Vert^2 = \Vert u\Vert^2, \qquad Ah = R^\top Q^\top Q u = R^\top u .
$$

The QP in $u$ is the same problem with $R^\top$ in place of $A$. Nothing is approximated, and it
solves several times faster: $u$ has no more entries than there are rows, and $R^\top$ is lower
trapezoidal, so about half of it is zero. Applying the reflectors to $u$ recovers $h$. Designs with
tails are put in the same form by whitening their tails (§3.7).

**Fallback.** When many rows are nearly dependent, $R$ is nearly singular, and the solver can stall
or return an inaccurate answer. Two rules cover this:

* A solve that fails numerically is retried in the direct form, with $A$ itself.
* Once a converged design fails the gross check (§2.7), every later round is solved directly.

### 2.3 Grids on FFT bins

A grid has a *density* $d$, the largest allowed value of $N\Delta\omega$: the number of taps times
the spacing. In a band, the grid is the band's two ends plus the frequencies $\pi i/K$ between them,
where

$$
K = \mathrm{nextpow2}\left\lceil N\pi/d \right\rceil .
$$

Those frequencies are bins of an FFT of length $m = 2K$, so one real FFT of the zero-padded taps (by
the `realfft` crate) gives $H$ at all of them. The FFT is used when it is cheaper than summing each
point directly, taken as $\text{points}\times N \gt 8K$. A band too narrow to hold a minimum number
of bins gets that many even steps instead.

* **Initial grids:** $d = 2$, with at least 4 points per band.
* **Check grids:** $d = 1$ while dragging (*coarse*) and $d = 0.25$ for final designs (*fine*).

With a delay, $N + t_d$ replaces $N$ in $K$ (§2.4), and each FFT bin is multiplied by
$e^{-j\omega t_d}$.

### 2.4 How dense the check grids must be

A constraint that holds at two neighbouring check points can still fail between them. Bernstein's
inequality bounds by how much. $H$ is a trigonometric polynomial of degree $N-1$, so

$$
\max|H''| \le (N-1)^2 \max|H| \le N^2\max|H| .
$$

Linear interpolation between two points $\Delta\omega$ apart is off by at most
$\max|H''|\thinspace\Delta\omega^2/8$. So between two check points that satisfy a constraint, $H$
can break it by at most

$$
\frac{(N\Delta\omega)^2}{8}\max|H| .
$$

The grids must therefore get denser as $|H|$ grows:

* **Gain and phase grids** are made denser by $\sqrt{\max|H|}$ over their band, up to 32 times. That
  keeps the possible dip the same as for $|H| = 1$. For a FIR design $\max|H|$ comes from an FFT.
  For a design with tails (§3) it comes from the gain band's constrained points, which include the
  junction at $\omega_{lo}$, where $|H|$ can be large.
* **The ceiling grid** is used as it is: on it $|H| \le H_{max}$, and the violation is measured
  relative to $H_{max}$.

When the exchange converges, $\max|H|$ is measured again. If it calls for grids more than 1.5 times
denser, they are rebuilt and the exchange continues.

**With a delay**, $H_d$ is not a trigonometric polynomial. But Bernstein's inequality also holds for
any bounded sum of complex exponentials with frequencies up to $N - 1 + t_d$, so $N + t_d$ takes the
place of $N$.

### 2.5 Finding the worst violations

Each constraint has a violation, positive where it is broken:

$$
v_a = 1 - \mathrm{Re}\thinspace H, \qquad
v_p = \arcsin\frac{\mathrm{Re}(e^{j(\pi/2-\theta)}H)}{|H|}, \qquad
v_m = \frac{|H|}{H_{max}} - 1 .
$$

$v_p$ is the angle by which the phase falls short of $\theta$, in degrees. A point counts as
violated above a limit of $10^{-5}$ for $v_a$ and $v_m$, and $0.001^\circ$ for $v_p$. Coarse designs
allow ten times as much, which spares them the last rounds of the exchange and halves their time.

On each check grid, every local maximum of the violation is a candidate. The true peak usually lies
between grid points, so a parabola is fitted through three points: the maximum, at $x_1$ with
violation $y_1$, and its two neighbours, at $x_0$ and $x_2$ with violations $y_0$ and $y_2$. With
$d_0 = x_1 - x_0$ and $d_2 = x_1 - x_2$, the parabola's vertex is at

$$
x_v = x_1 - \frac12\thinspace \frac{d_0^2(y_1-y_2) - d_2^2(y_1-y_0)}{d_0(y_1-y_2) - d_2(y_1-y_0)},
$$

clamped to $[x_0, x_2]$. The candidate is pursued if $y_1$ or the parabola's value at the vertex
exceeds the limit.

* **Coarse designs** add the vertex if the violation there, evaluated exactly, exceeds the limit,
  and otherwise the grid point. Adding an unchecked vertex could make the method cycle.
* **Fine designs** search between the neighbours by 30 golden-section steps, which narrow the
  bracket to $5\times10^{-7}$ of its width. They add the best of the grid point and the last two
  probes, if it is violated.

**The grossest violation.** The check point with the largest gross violation (§2.7) is added as
well, when it fails the gross check. For the gain floor and the ceiling that point is a peak anyway.
For the phase floor it need not be. The angle $v_p$ does not grow with $|H|$, so where an early
iterate crosses the origin inside the phase band, $v_p$ peaks at the crossing, however small $|H|$
is there and however far $H$ strays elsewhere. Constraining the crossing alone only moves it a
little each round, and the exchange stalls. The grossest point is where $H$ is furthest on the wrong
side, and constraining it removes the crossing.

**The solver's own tolerance.** A constrained point can itself be left in violation, by whatever the
solver's tolerance allows. That is negligible for most designs, but not when the QP is badly
conditioned, as for the limit of a wide band (§3.8). Its neighbours are then violated as much, and
constraining them too gains nothing: the exchange would only chase the solver's error round after
round. So a new point is added only if it is violated by the limit *more* than the worst
constrained point of its kind. And a frequency that is already constrained is never added again,
which would loop forever.

### 2.6 Pruning

After each solve, a constrained frequency is dropped if both of these hold:

* its multiplier is negligible: at most $10^{-6}$ of the largest (for a point with several rows, the
  norm of its multipliers);
* it is clearly slack: its violation is below −1000 times the fine limit.

This keeps each QP to the points that matter. A dropped point returns if it is violated again.

### 2.7 Stopping, and the gross check

The exchange stops when a round finds nothing to add. Two outcomes are failures, reported as
`Numerical`:

* **The round cap.** The design is still changing after 100 rounds.
* **The gross check.** The converged design breaks a constraint by more than 100 times the fine
  limit, at a check point or a constrained one. For this check the phase is not measured as an angle, which
  blows up where $H$ passes near 0. It is measured as $\mathrm{Re}(e^{j(\pi/2-\theta)}H)$
  relative to $\max(1, |H|)$, with a limit of $10^{-3}$.

The gross check is needed because Clarabel's tolerances are relative. Next to huge coefficients,
which arise with few taps and a steep phase floor at very low frequency, a "solved" problem can
still break a constraint visibly. A design that fails the check is solved once more in the direct
form (§2.2), and reported only if it fails again.

---

## 3. The infinite-tap limit

As $N \to \infty$ the minimum energy falls to a limit $E_\infty$, reached by an infinite causal
sequence $h_\infty$ with response $H_\infty$. The GUI draws $H_\infty$ as dotted curves: the best
that any number of taps could do.

Plain FIR designs approach the limit slowly. At $f_{lo} = 0.01$, $f_{hi} = 0.05$ and
$\theta = 30^\circ$, where $E_\infty = 1.4840$, 256 taps give 1.745 and 1024 give 1.550: the excess
falls only as $1/N$. The reason is that $H_\infty$ is *singular* at the band edges, and the
coefficients of a singular response die away as slowly as $1/n$. So the limit is not found by adding
taps. It is found as a few ordinary coefficients followed by **tails**: infinite sequences of fixed
shape, each with one free amplitude.

The rest of this section is about those tails: what they are (§3.1), which ones the limit needs and
why (§3.2 to §3.5), how many coefficients go before them (§3.6), and how they enter the QP of §2
(§3.7 and §3.8).

### 3.1 The model

The limit is described by coefficients $c[0], c[1], \dots$ on a basis chosen in §3.4. Until then
they can be read as taps. The model is

$$
c[n] \text{ free for } n \lt N, \qquad
c[n] = \sum_i a_i\thinspace t_i[n] \text{ for } n \ge N,
$$

where each $t_i$ is a tail and $a_i$ is its amplitude. The unknowns are the $N$ coefficients and
the amplitudes: a few dozen numbers in all. The energy is quadratic in them and every constraint is
linear or conic in them, so the problem is still the QP of §2.

Every tail has the form

$$
t[n] = q^n\thinspace n^{-s}\cos(n\phi_0 + \varphi),
$$

and there are two kinds:

| kind | shape | what it carries | where it goes |
|---|---|---|---|
| power law ($q = 1$) | $n^{-s}\cos(n\phi_0 + \varphi)$ | a singularity of the response at the frequency $\phi_0$ | every band edge (§3.3) |
| decaying ($s = 0$) | $(1-\delta)^n\cos(n\phi_0 + \varphi)$ | what the coefficients do before the power laws set in | between two singularities that lie close together (§3.5) |

Each comes in two phases, $\varphi = 0$ and $\varphi = \pi/2$, so that any phase is a combination of
the pair.

The power laws are the exact form of the limit's coefficients far out: for $n$ well beyond
$1/\Delta$, where $\Delta$ is the distance between neighbouring singularities. Two measures bring
that within reach of a few coefficients. A warped frequency axis (§3.4) moves the band to the middle
of the axis, however low it is. And where two singularities are still close together, decaying
tails (§3.5) fill in between the coefficients and the power laws. With both, a dozen coefficients
are typically within 0.01% of the limit's energy (§3.6).

### 3.2 Why the limit is singular

In the limit the constraints are active on whole intervals: $\mathrm{Re}\thinspace H = 1$ on the
gain band, and phase exactly $\theta$ on the phase band. Because $h_\infty$ is causal, each term
$h[n]e^{-j\omega n}$ stays bounded when $\omega$ is given a negative imaginary part, so $H_\infty$
is the boundary value of a function analytic in the lower half of the complex $\omega$-plane. The
constraints are boundary conditions on it, of a different kind on each interval. The function is
singular where the kind of condition changes, at the band edges, and those singularities set how
fast the coefficients decay. Everywhere else it is smooth.

A term $c\thinspace(\omega-\omega_0)^\beta$ of such a function is defined through the lower
half-plane. To the right of $\omega_0$ it is $c\thinspace|\omega-\omega_0|^\beta$. To the left,
where $\omega - \omega_0 = |\omega-\omega_0|\thinspace e^{-j\pi}$, it is

$$
c\thinspace|\omega-\omega_0|^\beta e^{-j\pi\beta} .
$$

Its argument is $\pi\beta$ less on the left than on the right. This **argument rule** fixes the
exponent wherever the constraints on the two sides fix the direction in which $H$ may move.

A singular term of the response contributes coefficients that oscillate at $\omega_0$ and decay as a
power, which is why the tails of the first kind are power laws:

$$
(\omega-\omega_0)^\beta \quad\longleftrightarrow\quad h[n] \sim \frac{\cos(n\omega_0+\varphi)}{n^{1+\beta}},
\qquad
\ln(\omega-\omega_0) \quad\longleftrightarrow\quad h[n] \sim \frac{\cos(n\omega_0+\varphi)}{n} .
$$

The *order* of a tail is its $s$. A singularity of exponent $\beta$ takes tails of orders
$1 + \beta$ and $2 + \beta$, for its first two terms, and a logarithm takes orders 1 and 2.

### 3.3 Power-law tails: the band edges

What happens at a band edge depends on which constraints are active on each side of it. There are
three cases.

**A floor stops: a logarithm.** At $\omega_{hi}$ the phase floor ends and nothing takes its place.
That puts a jump in the boundary data. The real and imaginary parts of a causal response are Hilbert
transforms of each other, and the Hilbert transform of a step is proportional to
$\ln|\omega - \omega_0|$. So a jump in one part comes with a logarithm in the other:

$$
H_\infty(\omega) \sim -c\thinspace \ln|\omega - \omega_{hi}|, \qquad
h_\infty[n] \sim \frac{\cos(n\omega_{hi} + \varphi)}{n} .
$$

$|H_\infty|$ is infinite at $\omega_{hi}$, so `Solution::response` returns $\infty$ within a
relative $10^{-9}$ of it. The next term is $(\omega-\omega_{hi})\ln(\omega-\omega_{hi})$, with
coefficients that decay as $n^{-2}$. Without a phase band the gain floor stops in the same way at
$\omega_{lo}$, and the logarithm is there instead.

**The two floors meet: a cusp.** At $\omega_{lo}$ the gain floor gives way to the phase floor. Let
$\delta H$ be the change in $H$ from its value at $\omega_{lo}$:

*  On the gain side, to the left, $\mathrm{Re}\thinspace H = 1$, so $\delta H$ is purely imaginary:
  $\arg\delta H = \pm\pi/2$.
*  On the phase side, to the right, $H$ moves along the ray at angle $\theta$, so
  $\arg\delta H = \theta$ or $\theta + \pi$.

By the argument rule a local solution $\delta H = c\thinspace(\omega-\omega_{lo})^\beta$ needs
$\theta - \pi\beta$ to be $\pm\pi/2$, up to a multiple of $\pi$:

$$
\beta = \frac{\theta}{\pi} - \frac12 + m, \qquad m = 0, 1, 2, \dots
$$

The term with $m = 0$ is infinite at $\omega_{lo}$, though its energy is finite. Both floors allow
it, with $H$ running off to infinity along $+j$ on the gain side and along $+e^{j\theta}$ on the
phase side. But in that direction it only adds energy, and in the opposite direction, which would
save energy, it breaks the phase floor. So its amplitude at the optimum is zero, and the expansion
starts at $m = 1$:

$$
\alpha = \frac12 + \frac{\theta}{\pi}, \qquad
H_\infty - H_\infty(\omega_{lo}) \sim |\omega-\omega_{lo}|^{\alpha}, \qquad
h_\infty[n] \sim \frac{\cos(n\omega_{lo} + \varphi)}{n^{1+\alpha}} .
$$

The response is continuous at $\omega_{lo}$, where its value is the corner
$H = \sec\theta\thinspace e^{j\theta}$ of §1.2, and leaves it as a cusp. The cusp is sharpest for
small $\theta$, a square root, and flattens to a corner as $\theta$ nears $90^\circ$.

Two checks confirm the exponent. With it, the energy settles fast in the number of coefficients:
at $f_{lo} = 0.01$, $f_{hi} = 0.05$ and $\theta = 30^\circ$, 12 give 1.484018 and 24 give 1.484007,
against 1.484006 from 96. And if the order is varied, the energy at a fixed number of coefficients
is least at $1 + \alpha$. (An order of $1.5 - \theta/\pi$, which comes of taking the argument to
turn the other way, leaves the energy 0.4% high at 16 coefficients and still 0.03% high at 256.)

**A floor gives way to the ceiling: a junction.** With a ceiling the logarithm is impossible, since
$|H| \le H_{max}$. What replaces it is an interval $[\omega_{hi}, \omega_b]$ where
$|H| = H_{max}$. It starts at $\omega_{hi}$ itself, and the optimum chooses where it ends. Below
$\omega_{hi}$ the phase floor stays active, and $|H|$ rises to reach $H_{max}$ exactly at
$\omega_{hi}$. The two constraints cannot both be active on an interval: there $H$ would be the
constant $H_{max}e^{j\theta}$, and an analytic function that is constant on an interval is constant
everywhere.

So at $\omega_{hi}$ the response turns off the ray at angle $\theta$ onto the circle
$|H| = H_{max}$. On the left $\delta H$ lies along $e^{j\theta}$, and on the right along the
circle's tangent, $je^{j\theta}$. The two directions are $\pi/2$ apart, so the argument rule gives
$\beta = 1/2$, and after it $3/2$. (The root $-1/2$ is unbounded, which the ceiling rules out.) The
response has a square-root singularity at $\omega_{hi}$, and its coefficients decay as $n^{-3/2}$.

Without a phase band the same happens at $\omega_{lo}$, but there the response turns onto the circle
from the line $\mathrm{Re}\thinspace H = 1$, which it leaves at $H = 1 - j\sqrt{H_{max}^2 - 1}$.
Line and circle meet at the angle $\arccos(1/H_{max})$, not a right angle, and the rule gives

$$
\beta = 1 - \frac{1}{\pi}\arccos\frac{1}{H_{max}},
$$

between 1/2 for a high ceiling and 1 for the lowest.

At the far end, $\omega_b$, nothing takes over from the ceiling, and the response leaves the circle
smoothly: the ceiling's multiplier falls to zero there instead of jumping. That leaves a weaker
singularity, at a frequency that is not known in advance. No tail models it. The coefficients before
the tails do, and it is what needs the most of them (§3.6).

How wide the interval is depends on how far the ceiling is from where the logarithm would have
reached, and it can be narrower than anything the plots show. Outside a narrow interval the response
still looks like the logarithm, and the coefficients decay as $n^{-1}$ out to
$n \approx 1/(\omega_b - \omega_{hi})$ before they turn to $n^{-1-\beta}$. So under a ceiling the
edge keeps the logarithm's tails beside the junction's:

*  **A narrow interval.** The order-1 tails give the logarithm. The ceiling is imposed to within a
  hair of the edge on both sides (§3.8), so the model exceeds $H_{max}$ only inside that sliver. A
  response that is capped there instead differs in energy by about the sliver's width, so nothing
  is gained by the excess. A ceiling far above the response then costs nothing, as it should: at
  $H_{max} = 10^4$ the energy is that of no ceiling to six digits.
*  **A wide interval.** The junction's tails take over, and the order-1 tails get no amplitude. At
  $f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$ and $H_{max} = 3.5$ the interval runs from
  $f_{hi}$ to about 0.11, and the energy is 2.4627. Plain FIR designs approach the same value as
  $1/N$: 2.643 with 1024 taps and 2.552 with 2048, which extrapolates to 2.46.

**The orders, in sum:**

| edge | singularity | orders $s$ of its tails |
|---|---|---|
| $\omega_{hi}$, or $\omega_{lo}$ without a phase band | logarithm | 1, 2 |
| the same, under a ceiling | logarithm, capped at a junction of exponent $\beta$ | 1, $1 + \beta$, 2, $2 + \beta$ |
| $\omega_{lo}$ with a phase band | cusp of exponent $\alpha = 1/2 + \theta/\pi$ | $1 + \alpha$, $2 + \alpha$ |

**A delay** changes none of this. The edge conditions hold for $H_d$, and
$H = e^{j\omega t_d}H_d$ differs from it by a factor that is smooth at the band edges. So $H$ has
singularities of the same orders at the same places, and each edge's second tail takes up the
factor's slope.

**A phase band of a single point**, $\omega_{hi} = \omega_{lo}$, counts as no phase band in the
limit. A feature that narrows as the taps grow can meet a phase floor at one point with vanishing
energy, so the infimum is the gain-only one, and FIR designs approach it very slowly. So `design`
drops the point from the limit.

### 3.4 The warped axis

The power laws are exact only far out, at $n$ well beyond $1/\Delta$, where $\Delta$ is the distance
between neighbouring singularities: the band edges, and their mirror images at negative
frequencies. For a band at low frequency $\Delta$ is small, and ordinary taps would be needed out to
several times $1/\omega_{lo}$ before the tails could take over.

Instead the limit is designed on a warped frequency axis $\phi$,

$$
\tan\frac{\phi}{2} = r\tan\frac{\omega}{2}, \qquad r \ge 1,
$$

which maps $[0, \pi]$ onto itself and stretches the low frequencies by $r$. The warp belongs to an
orthonormal basis of the causal sequences, the discrete Laguerre functions with pole
$a = (r-1)/(r+1)$. The $k$-th function has the response

$$
L_k(\omega) = A(\phi)\thinspace e^{-jk\phi}, \qquad
A(\phi) = \frac{\sqrt{1-a^2}}{1 - a e^{-j\omega}} = \frac{(r+1) + (r-1)e^{-j\phi}}{2\sqrt r} .
$$

So a filter with coefficients $c[k]$ in this basis has

$$
E = \sum_k c[k]^2, \qquad H(\omega) = A(\phi)\thinspace C(\phi), \qquad C(\phi) = \sum_k c[k]e^{-jk\phi} .
$$

The design problem keeps its form. The unknowns are the $c[k]$, the objective is still the sum of
their squares, and each constraint is still linear in them, with $A(\phi)e^{-jk\phi}$ in place of
$e^{-j\omega n}$. Everything in §2 applies on the $\phi$ axis, with $A$ as one more factor beside
the delay's. The singularities keep their kinds and orders too: the warp is a smooth change of
variable, and $A$ is smooth and never zero, so $C$ is singular at the warped band edges exactly as
$H$ is at the true ones. The model of §3.1 is therefore a model of $c[k]$ in $k$, with its tails at
the warped edges.

`design` takes

$$
r = \max\left(1, \frac{1}{\sqrt{\tan(\omega_{lo}/2)\tan(\omega_{hi}/2)}}\right),
$$

or $1/\tan(\omega_{lo}/2)$ without a phase band. That puts the band edges symmetrically about
$\phi = \pi/2$, as far from each other and from their mirror images as they can be, and never
squeezes the low frequencies. With $r = 1$ the basis is the ordinary taps.

Three details:

*  **Scaling.** At low frequencies $|A|$ is about $\sqrt r$ on the bands, and the energy is of order
  $1/r$, which can be far below the solver's absolute tolerance. So the QP is solved with
  $A/\sqrt r$, whose coefficients are $\sqrt r$ times the true ones, and its solution is scaled
  back.
*  **Grids.** $A\thinspace C$ is a trigonometric polynomial of degree $N$ in $\phi$, so $N + 1$
  replaces $N$ in the grid spacing (§2.3). The delay's factor $e^{-j\omega t_d}$ is not smooth in
  $\phi$: towards $\phi = \pi$ the true frequency moves $r$ times faster than $\phi$. So the delay
  does not enter the spacing. Each band gets extra points instead, evenly spaced in $\omega$ with
  $t_d\Delta\omega$ at most the grid's density.
*  **Low frequencies.** Scaling every frequency down by $k$ scales $r$ up by $k$ and leaves the
  warped problem unchanged, except for the delay, which matters less and less. So the limit costs
  the same to compute at $f_{lo} = 10^{-8}$ as at $10^{-2}$, and its energy scales as $1/k$: at
  $f_{hi} = 2f_{lo}$ and $\theta = 30^\circ$, $E/f_{lo}$ is 31.861 from $f_{lo} = 10^{-6}$ down.

### 3.5 Decaying tails: close pairs of singularities

The warp centres the band, but it cannot keep every singularity away from every other. Each band
edge is a singularity of $C$, and so is its mirror image at $-\phi$, since the response at negative
frequencies is the conjugate. Three pairs can end up close together:

| pair | its midpoint | close when |
|---|---|---|
| the lower edge and its mirror image | $\phi = 0$ | the phase band is wide |
| the upper edge and its mirror image | $\phi = \pi$ | the phase band is wide |
| the two edges of the phase band | the middle of the band | the phase band is narrow |

On the warped axis, a wide band with $f_{hi}/f_{lo} = \rho$ has its edges about $2/\sqrt\rho$ from
the ends of the axis, and a narrow one has them about $\ln\rho$ apart.

Out to $n \approx 1/\Delta$ the power laws do not yet hold, and the coefficients follow some other
course:

*  **A wide band.** Between its edges the response has the constant phase $\theta$, so it is close
  to a fractional power, a constant times $(j\tan(\phi/2))^{2\theta/\pi}$, which is singular at both
  ends of the axis. Its coefficients go as powers of $n$ set by $\theta$, until $n$ is large enough
  to tell an edge and its mirror image apart.
*  **A narrow band.** From a distance the band is one feature of width $\Delta$. Its coefficients
  oscillate at the band's frequency with an amplitude that changes slowly, until $n$ is large
  enough to tell its two edges apart.

Ordinary coefficients would have to run out past $1/\Delta$, so their number would grow as
$\sqrt\rho$ for a wide band and as $1/\ln\rho$ for a narrow one. Instead, each close pair gets
decaying tails at its midpoint $\phi_m$,

$$
t[n] = (1-\delta)^n\cos(n\phi_m + \varphi), \qquad
\delta = \delta_0, \enspace \frac{\delta_0}{1.5}, \enspace \frac{\delta_0}{1.5^2}, \enspace \dots
$$

*  **The fastest rate** is $\delta_0 = 4/N$ (at most 1/2). A faster tail has died away by the end
  of the coefficients, which do its work already.
*  **The slowest rate** is a quarter of half the distance between the pair. Further out the power
  laws hold.
*  **Phases.** Both, as for every tail, except at $\phi_m = 0$ and $\pi$, where the sine is
  identically zero.

A pair further apart than about $32/N$ gets none, so an ordinary band has few of these tails or none
at all: at $\rho = 5$ and $N = 24$, none.

**Why exponentials.** There are two ways to see it. In $n$: a sum of exponentials whose rates are
in a fixed ratio follows any power of $n$ closely over the range the rates span, because $n^{-p}$ is
an integral of $e^{-nt}$ over $t$ with the weight $t^{p-1}$, and the sum is that integral taken in
equal steps of $\ln t$. In frequency: each tail is a pole just inside the unit circle, at the
distance $\delta$ behind the midpoint, and a row of poles closing in on a point by a fixed ratio is
the standard way to approximate a function that is singular there. (Fractional-order filters are
built from such rows.) The ratio matters: with each rate 2 times slower than the last instead of
1.5, wide-band energies are ten times less accurate or worse.

**What they gain.** Energy error with 32 coefficients and power laws only, and with 24 coefficients
and decaying tails as well:

| phase band | power laws only | with decaying tails |
|---|---|---|
| 0.1% wide ($f_{lo} = 0.01$, $\theta = 45^\circ$) | 2.7% | 0.02% |
| 1% wide | 1.2% | 0.008% |
| 10% wide ($\theta = 30^\circ$) | 0.05% | 0.001% |
| 300 to 1 ($f_{hi} = 0.3$, $\theta = 45^\circ$) | 0.24% | 0.006% |
| 3000 to 1 | 2.4% | 0.001% |
| $10^5$ to 1 ($f_{hi} = 0.1$, $\theta = 30^\circ$) | 17% | 0.003% |

### 3.6 How many coefficients

Since the tails carry nearly all of the limit, few coefficients are needed before them, and more do
not help much. `limit_taps` gives

| design | $N$ |
|---|---|
| while dragging | 12 |
| final | 24 |
| final, under a ceiling | 32 |

A ceiling gets more because of its far end $\omega_b$, which has no tail (§3.3). At
$f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$ and $H_{max} = 3.5$ the energy is 1.0% high
with 12 coefficients, 0.5% with 24, 0.2% with 32 and 0.01% with 64. Without the ceiling it is
0.001% high with 12.

**Accuracy.** Over about 580 feasible specifications, the energy's error against the best estimate
(the least that any number of coefficients up to 96 gives) is:

| | dragging | final |
|---|---|---|
| no ceiling, half within | 0.001% | 0.001% |
| no ceiling, nine in ten within | 0.02% | 0.02% |
| no ceiling, worst | 0.9% | 0.2% |
| ceiling, half within | 0.02% | 0.01% |
| ceiling, nine in ten within | 0.5% | 0.2% |
| ceiling, worst | 10% | 1.9% |

The specifications span $f_{lo}$ from $10^{-8}$ to 0.15, phase bands from 0.1% wide to $10^6$ to 1,
$\theta$ from $0.5^\circ$ to $85^\circ$, ceilings from $1.5\sec\theta$ upward, and delays of 0 and
1.5. The worst cases without a ceiling have a delay and a band that reaches 0.75 of
Nyquist. Left out of the table are wide bands (25 to 1 and more) with a delay of 1.5, which are
within 3% for nine in ten and 13% at worst, and the specifications that fail (§3.8).

**Time.** One design, in milliseconds on one core:

| specification | dragging | final |
|---|---|---|
| $f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$ | 3 | 10 |
| the same, $H_{max} = 3.5$ | 27 | 80 |
| a band 1% wide | 10 | 45 |
| a band 3000 to 1 | 25 | 90 |
| a band $10^5$ to 1 | 30 | 140 |

More coefficients cost more than they gain. Each doubling takes about three times as long, and far
out the tails' sums lose accuracy (§4.1), so that some tails have to be dropped (§3.7).

### 3.7 Response and energy of the tails

Both need sums of the form

$$
T_s(N, q, x) = \sum_{n\ge N} n^{-s}q^n e^{jnx}
= \mathrm{Li}_s(qe^{jx}) - \sum_{n=1}^{N-1} n^{-s}q^n e^{jnx},
$$

a polylogarithm (§4.1) minus a finite sum. For a decaying tail $s = 0$ and the sum is geometric,
$z^N/(1-z)$ with $z = qe^{jx}$.

**Response.** Writing the cosine as two exponentials, a tail
$t[n] = q^n n^{-s}\cos(n\phi_0 + \varphi)$ has the response

$$
\sum_{n\ge N} t[n]e^{-j\phi n} = \tfrac12\left[e^{j\varphi}\thinspace T_s(N, q, \phi_0-\phi) + e^{-j\varphi}\thinspace T_s(N, q, -\phi_0-\phi)\right] .
$$

**Folding the heads.** Subtracting each tail's first $N-1$ terms at every frequency would be slow.
Instead the code moves them into the coefficients. Let $g_i[n] = t_i[n]$ for $1 \le n \lt N$, and 0
at $n = 0$. Then the variables $x = (c[0], \dots, c[N-1], a_1, \dots, a_m)$ have the same response
as the folded vector

$$
y = \bigl(c - \textstyle\sum_i a_i g_i, \enspace a_1, \dots, a_m\bigr)
$$

whose tails run from $n = 1$ instead of $n = N$. So a constraint point stores only the tails' full
sums, computed once per frequency, and evaluating $H$ there costs one polynomial and one product per
tail.

**Energy.** $E = \sum_{n \lt N} c[n]^2 + a^\top G a$, where $G$ is the tails' Gram matrix. By the
product formula for cosines, with $q = q_iq_j$ and $s = s_i + s_j$,

$$
G_{ij} = \sum_{n\ge N} t_i[n]\thinspace t_j[n] = \tfrac12\mathrm{Re}\left[e^{j(\varphi_i-\varphi_j)}\thinspace T_s(N, q, \phi_i-\phi_j) + e^{j(\varphi_i+\varphi_j)}\thinspace T_s(N, q, \phi_i+\phi_j)\right] .
$$

**Whitening.** Factor $G = LL^\top$ (Cholesky) and let $u = L^\top a$. Then
$a^\top G a = \Vert u\Vert^2$, so in the variables $(c[0], \dots, c[N-1], u)$ the QP has $P = I$
again, and the QR reduction of §2.2 applies. A row's coefficients on the tails become $L^{-1}$ times
what they were. That makes designs with tails two to five times faster than solving with $P$ as it
stands.

**Dropping.** The power laws are factored first, in order of $s$, and then the decaying tails, and
a tail that is numerically a combination of those before it is dropped. That is decided by what is
left of its diagonal entry after the earlier tails are projected out. A tail is kept if the
remainder is above $10^{-8}$ of the entry, so that the tail is at least $10^{-4}$ radians from the
span of the others, and above $10^{-13}$, which is clear of the rounding in $T_s$ (§4.1). Decaying
tails with neighbouring rates are close to each other, so a few of them usually go.

### 3.8 Safeguards for tails

**The second phase row.** Over infinite sequences, the problem has a second, much cheaper family of
solutions. In it $H$ *jumps* at $\omega_{lo}$ and then points along $-e^{j\theta}$ on part of the
phase band, which the half-plane of §1.1 allows. At $f_{lo} = 0.01$, $f_{hi} = 0.05$ and
$\theta = 30^\circ$ its energy is about 0.036, against 1.484 for the true limit.

No FIR filter can approach that family. A finite filter's response is continuous, so it must satisfy
both floors at $\omega_{lo}$ itself, and that keeps every finite filter a fixed distance from the
jump. The FIR optimum therefore converges to the continuous solution, not the cheap one (a
Lavrentiev gap). The tails cannot make the jump either: the cusp at $\omega_{lo}$ is continuous.
(Tails of too low an order there could come close enough to slip into the cheap family, and did.)
As a guard, designs with tails still add a second row at each phase point,
$\mathrm{Re}(e^{-j\theta}H) \ge 0$, which keeps $H$ on the $+e^{j\theta}$ side of the origin. The
two rows together confine the phase to $[\theta, \theta + \pi/2]$. The true limit satisfies the new
row anyway, since on the phase band it lies along $+e^{j\theta}$ with $|H| \ge 1$. The violation
$v_p$ of §2.5 becomes the larger of the angle below $\theta$ and the angle beyond
$\theta + 90^\circ$.

**Only the orders that occur.** A power law of an order the optimum does not have is not harmless.
One that is singular enough can break a constraint closer to its edge than any check point, and gain
energy by it. The $m = 0$ term of §3.3 is the example: offered to the solver, it is taken up with
the sign that breaks the phase floor closer to $\omega_{lo}$ than the nearest check point, and the
energy falls by 0.1% at $\theta = 30^\circ$ and 5% at $60^\circ$. Decaying tails carry no such
risk: their responses are smooth.

**Grids for tails.** The check grids of a design with tails have three additions.

*  **At the band edges**, where the power laws are singular, points crowd each end of every band:
  at $10^{-k/2}$ of the band's width from the end, for $k$ from 1 to 16. The ceiling's grid is split
  at every band edge, so that it crowds both sides of each.
*  **At a logarithm**, no point comes within a hair of the singularity: $2\times10^{-10}$ of its
  distance from the nearer end of the warped axis, which is about that fraction of its true
  frequency. Points that would are moved out to that distance, on the band's side, which keeps the
  grid in order however narrow the band.
*  **Around a close pair** (§3.5), the tails' responses vary with the distance $d$ from the pair's
  midpoint, in proportion to $d$. So on either side of the midpoint there are points at distances
  that grow by the ratio $1 + \text{density}/2$, from a quarter of half the pair's separation out to
  $2/(N+1)$, where the ordinary grid is as dense.

**Where the limit fails.** In a wide phase band the response grows as a power of frequency, by a
factor of about $\rho^{2\theta/\pi}$ from one edge to the other, and the coefficients must cancel
almost completely to hold the gain floor at the low end. When the solver's tolerance is not enough
for that, `design` reports `Numerical`, and the GUI draws no limit. At $\theta = 30^\circ$ bands of
$10^6$ to 1 still work. At $60^\circ$ they fail from about $3\times10^4$ to 1, and at $85^\circ$
from a few hundred to 1. A delay of a sample or more makes it worse, the more so the higher the
band reaches.

---

## 4. Special functions

### 4.1 The polylogarithm

The tails need $\mathrm{Li}_s(z)$, the sum of $n^{-s}z^n$ over $n \ge 1$, at $z = qe^{jx}$: on
the unit circle ($q = 1$) for the power laws, with real $s \ge 1$, and inside it
($1/2 \le q \lt 1$) wherever a decaying tail is involved. `Polylog::at` uses the expansion about
$z = 1$. With $\mu = \ln q + jx$ and $x$ reduced to $[-\pi, \pi)$,

$$
\mathrm{Li}_s(e^{\mu}) = \Gamma(1-s)\thinspace (-\mu)^{s-1} + \sum_{k\ge 0} \frac{\zeta(s-k)}{k!}\thinspace \mu^k .
$$

For integer $s$, both $\Gamma(1-s)$ and the term $k = s-1$, which contains $\zeta(1)$, are infinite,
and their poles cancel. The pair is replaced by

$$
\frac{\mu^{s-1}}{(s-1)!}\left(H_{s-1} - \ln(-\mu)\right), \qquad H_m = \sum_{i=1}^m \frac1i .
$$

For $s = 1$ this gives $\mathrm{Li}_1(e^{jx}) = -\ln(1-e^{jx})$. For $s = 0$, the sum of two
decaying tails' orders, the series is geometric, $z/(1-z)$, and needs none of this.

* **Truncation.** By the functional equation of §4.2, the coefficients $\zeta(s-k)/k!$ shrink about
  as fast as $(2\pi)^{-k}$. With $|x| \le \pi$ and $q \ge 1/2$, $|\mu|$ is at most 3.3, so the
  terms fall about as fast as $2^{-k}$, and the code keeps 60 of them.
* **Precomputation.** The coefficients and $\Gamma(1-s)$ depend only on $s$, so they are computed
  once per tail order, the gamma function by `libm::tgamma`. The series is then summed by Horner's
  rule.
* **Cancellation.** A tail sum far out is a small number, found by subtracting the head from the
  polylogarithm. The usual route to the polylogarithm, through Jonquière's inversion formula and
  Hurwitz zeta values, cancels heavily and loses that small number's accuracy. The expansion above
  does not cancel, so the polylogarithm is good to about $10^{-16}$. The subtraction still leaves
  that as an absolute error in a sum of size $N^{1-s}$. For the Gram matrix's largest order,
  $s_i + s_j = 5$, that is 4 parts in $10^{10}$ at $N = 32$ but 2 in $10^6$ at $N = 256$, which is
  why tails that the matrix cannot tell apart are dropped (§3.7).

### 4.2 The Riemann zeta function

For $s \ge 0$, apart from the pole at $s = 1$, `zeta` uses Euler–Maclaurin summation. It sums the
first $M - 1 = 12$ terms directly and corrects the rest with Bernoulli numbers up to $B_{16}$:

$$
\zeta(s) \approx \sum_{n=1}^{M-1} n^{-s} + \frac{M^{1-s}}{s-1} + \frac{M^{-s}}{2} + \sum_{j=1}^{8} \frac{B_{2j}}{(2j)!}\thinspace s(s+1)\cdots(s+2j-2)\thinspace M^{-s-2j+1} .
$$

For $s \lt 0$ it uses the functional equation,

$$
\zeta(s) = 2^s\pi^{s-1}\sin\left(\frac{\pi s}{2}\right)\Gamma(1-s)\thinspace \zeta(1-s) .
$$
