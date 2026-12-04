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
* **Ceiling.** $|H| \le H_{max}$ keeps $H$ in a disc. A disc is the intersection of the half-planes
  that touch it, $\mathrm{Re}(e^{-j\psi}H) \le H_{max}$ for every direction $\psi$, and each of
  those is linear in $h$.

All three are convex and the objective is a strictly convex quadratic, so the optimum is unique.

### 1.2 Quick infeasibility tests

Two conditions rule a specification out before any design is attempted. `design` tests them first:
they cost nothing, and the method of §2 can be slow to prove that there is no design.

**A ceiling below the corner.** At $\omega_{lo}$ both floors apply. Of the points that satisfy both,
the nearest to the origin is the corner $H = \sec\theta\thinspace e^{j\theta}$, so every feasible
filter has $|H(\omega_{lo})| \ge \sec\theta$. A ceiling below $\sec\theta$ is therefore infeasible.
Without a phase band ($\omega_{hi} \lt \omega_{lo}$) the bound is
$|H| \ge \mathrm{Re}\thinspace H \ge 1$.

**More lead than the taps can give.** The phase of an $N$-tap filter can lead by only so much, and
by less the higher the frequency. Factor the response over its zeros $z_k$, of which there are at
most $N-1$:

$$
H(\omega) = h[0]\prod_k\left(1 - z_k e^{-j\omega}\right)
= h[0]\thinspace e^{-j(N-1)\omega}\prod_k\left(e^{j\omega} - z_k\right) .
$$

So the phase of $H$ is, up to a constant, the sum of the directions of the arrows drawn from each
zero to the point $e^{j\omega}$ on the unit circle, less $\omega$ for each zero. Follow the arrows
as the point moves along the circle from DC, where it is at 1, to $e^{j\omega}$:

* **Pairs.** The taps are real, so the zeros are real or come in conjugate pairs. The arrow from
  $\bar z$ is the mirror image of the arrow from $z$ to the mirrored point. So while the point moves
  from 1 to $e^{j\omega}$, the arrow from $\bar z$ turns as far as the arrow from $z$ does while the
  point moves from $e^{-j\omega}$ to 1. Together the pair's arrows turn as far as the one arrow
  from $z$ does over the whole arc from $e^{-j\omega}$ to $e^{j\omega}$.
* **A zero inside the circle.** Its arrow turns once round, by $2\pi$, as the point goes all the way
  round the circle. While the point is on the rest of the circle, an arc of length
  $2\pi - 2\omega$, the arrow turns by more than half the arc's length: an arc subtends half its
  length at a point on the circle (the inscribed angle), and more at a point inside. That leaves
  less than $2\pi - (\pi - \omega) = \pi + \omega$ for the arc from $e^{-j\omega}$ to $e^{j\omega}$.
* **A zero outside the circle.** Its arrow only swings to and fro, through less than half a turn.

So a pair's arrows turn by less than $\pi + \omega$, and since each zero also costs a lag of
$\omega$, the pair raises the phase by less than $(\pi + \omega) - 2\omega = \pi - \omega$. A real
zero is its own mirror image, and by the same symmetry does half as much. Counting the phase
continuously from DC, then,

$$
\arg H(\omega) - \arg H(0) \le (N-1)\thinspace\frac{\pi - \omega}{2} .
$$

The bound is approached with every zero just inside the circle, at a frequency below $\omega$.

Now for what the floors ask. At DC, $H_d = H$ is real and at least 1. Up to $\omega_{lo}$ the gain
floor keeps $H_d$ within $90^\circ$ of the positive real axis, and through the phase band the phase
floor holds its phase between $\theta$ and $\theta + 180^\circ$. And $H = e^{j\omega t_d}H_d$ leads
$H_d$ by $\omega t_d$. So at the top of the phase band the phase of $H$, counted from DC, is at
least $\theta + \omega_{hi}t_d$, and the specification is infeasible if

$$
\theta + \omega_{hi}t_d \gt (N-1)\thinspace\frac{\pi - \omega_{hi}}{2} .
$$

Without a phase band the same holds at $\omega_{lo}$ with $-\pi/2$ in place of $\theta$.

For example, 32 taps have at most $31 \times 4.5^\circ = 139.5^\circ$ of lead to give at
$f = 0.95$. A phase floor of $30^\circ$ up to there, after a delay of half a sample, asks for
$30^\circ + 85.5^\circ$, which can be had: with $f_{lo} = 0.2$, at an energy of about 4800. After
a delay of one sample it asks for $201^\circ$, which cannot.

**At Nyquist** the right side is zero for every $N$. So a phase band that reaches Nyquist is
infeasible for any number of taps, and in the infinite-tap limit, as soon as there is any lead to
make up: $\theta \gt 0$, or a delay. With neither, $H = 1$ meets it.

---

## 2. Finite filters: an exchange of cuts

Each constraint must hold at every frequency in its band, which is infinitely many inequalities on
the $N$ taps (a *semi-infinite* program). At the optimum only a few of them *bind*, that is, hold
with equality. The design is found by collecting those few.

At a single frequency each constraint is one linear inequality on the taps, here called a **cut**
(§2.1). The method keeps a list of cuts and repeats one round:

1. **Solve.** Find the taps of least energy that satisfy every cut on the list (§2.2 to §2.4).
2. **Check.** Evaluate that filter's response on dense *check grids*, and find where each constraint
   is still broken (§2.5 to §2.7).
3. **Cut.** Add a cut at each peak of the violation. If no peak is beyond its limit, the design is
   done.

The list starts as a sparse sampling of the two floors. Every cut is something the true constraints
imply, so the taps of step 1 never have more energy than the optimum, and as the list grows their
energy rises toward it. This is an *exchange* method, of the cutting-plane kind. Its list only
grows (§2.7).

Designs are made at two levels. A **coarse** design is a quick one, made while a parameter is being
dragged in the GUI. A **fine** design is the final one, made when it is released. They differ in the
density of their check grids (§2.5), in how much violation they allow, and in how they refine a
peak (both §2.7).

### 2.1 Cuts

A cut is an inequality $a\cdot h \ge b$, where $a\cdot h$ is the sum of $a[n]h[n]$ over the taps.
The vector $a$ is the cut's *normal*. All three constraints give cuts of one form: for a complex
number $\kappa$,

$$
\mathrm{Re}\left(\kappa\thinspace H(\omega)\right) = \sum_n h[n]\thinspace |\kappa|\cos(n\omega - \arg\kappa) \ge b .
$$

| constraint | at $\omega$ it says | $\kappa$ | $b$ |
|---|---|---|---|
| gain floor | $\mathrm{Re}\thinspace H \ge 1$ | 1 | 1 |
| phase floor | $\mathrm{Im}(e^{-j\theta}H) \ge 0$ | $-je^{-j\theta}$, times a scale | 0 |
| ceiling | $\mathrm{Re}(e^{-j\psi}H) \le H_{max}$ | $-e^{-j\psi}/H_{max}$ | $-1$ |

* **The floors** are their constraints exactly, since $\mathrm{Re}(-jz) = \mathrm{Im}\thinspace z$.
  Designs with tails give the phase floor a second cut (§3.8).
* **The ceiling** is the disc $|H| \le H_{max}$, the intersection of the half-planes that touch it
  (§1.1). A cut is one of those half-planes. When a response has gone through the circle at some
  frequency, the cut made there takes $\psi = \arg H$: the half-plane that touches the circle at
  the point nearest to $H$, which is the one that $H$ breaks by the most. If a later response goes
  through the circle elsewhere at the same frequency, it gets another cut there. With every cut
  linear, step 1 never has to deal with a cone: it asks for the point of a polyhedron that is
  nearest the origin.
* **Scale.** A cut can be multiplied through by any positive number. Each is scaled so that the
  amount by which a response breaks it is that constraint's violation (§2.7): the gain floor's
  $1 - \mathrm{Re}\thinspace H$ as it stands, the ceiling's $|H|/H_{max} - 1$ by the division
  above, and the phase floor's angle in degrees by the scale $(180/\pi)/|H|$, with $|H|$ taken
  from the response that the cut was made for (and never less than $10^{-6}$, §2.7).
* **With a delay**, the floors are constraints on $H_d$, so tap $n$ enters them with
  $(n + t_d)\omega$ in place of $n\omega$.

So every cut's normal is a sampled sinusoid, $a[n] = \lambda\cos(n\omega + \varphi)$. §2.3 makes
use of that.

### 2.2 The least energy within the cuts

Step 1 is the problem

$$
\min_h \tfrac12\Vert h\Vert^2 \quad\text{subject to}\quad Ah \ge b,
$$

where each row of $A$ is a cut's normal.

**What the answer looks like.** The optimum is a combination of the normals of the cuts that bind,
with no negative weight:

$$
h = A^\top u, \qquad u \ge 0, \qquad u_i = 0 \text{ unless cut } i \text{ binds} .
$$

The weight $u_i$ is the cut's *multiplier*. It says what the cut costs: relaxing the cut a little,
by lowering its $b_i$, lowers $\tfrac12\Vert h\Vert^2$ by $u_i$ times as much. So the optimum is
known once its **working set** is: the set $W$ of cuts that bind. Given $W$, with $A_W$ and $b_W$
its rows of $A$ and $b$,

$$
h = A_W^\top u, \qquad A_W A_W^\top u = b_W ,
$$

which is the point of least energy at which the working set's cuts all hold with equality.

**The method** is Goldfarb and Idnani's dual active-set method. It keeps a working set whose
multipliers are all non-negative. Then $h$ is the optimum over the working set's cuts alone, and
its energy is a lower bound on the optimum over them all. If $h$ breaks no other cut, it is the
answer. Otherwise the cuts that it breaks are brought in one at a time, the most broken first, and
then all the cuts are looked over again. Such *passes* go on until one finds no broken cut. A
broken cut $p$ is brought in like this:

1. **Split** its normal into a combination of the working set's normals and a remainder $e$ at
   right angles to them all: $a_p = A_W^\top r + e$.
2. **Step.** Move $h$ along the remainder, to $h + te$. That leaves the working set's cuts holding
   with equality, since $e$ is at right angles to their normals, and it raises $a_p\cdot h$ by
   $t\Vert e\Vert^2$. So the *full step*, the shortfall $b_p - a_p\cdot h$ over $\Vert e\Vert^2$,
   brings cut $p$ to equality. Meanwhile the multipliers change to keep $h = A^\top u$: cut $p$'s
   own grows as $t$, and the working set's change to $u - tr$.
3. **Full step.** If no multiplier turns negative on the way, the full step is taken, and cut $p$
   joins the working set.
4. **Partial step.** Otherwise the step stops where the first multiplier reaches zero. That cut
   leaves the working set, since it no longer holds $h$ back, and the method returns to 1 with
   what is left of the shortfall.
5. **No remainder.** If $a_p$ is a combination of the working set's normals, $h$ cannot move
   without breaking one of their cuts. Then only the multipliers move, in the same way, until one
   reaches zero and its cut leaves, which gives $h$ a direction to move in. If none of them falls,
   no $h$ satisfies the working set's cuts and cut $p$ together (§2.4).

No step lowers the energy and every full step raises it, so the method cannot go round in
circles: it ends at the optimum.

**Why this method.** An exchange round changes the problem by adding cuts that the last answer
breaks. The dual method starts from exactly that position: the last round's working set, which is
still valid, and broken cuts to bring in. So a round costs only as many steps as it changes the
working set, and a general solver that starts every round from nothing is one or two orders of
magnitude slower here (§2.8).

**Between rounds** the working set is kept. The new cuts are put straight into it, as far as their
normals are independent of it, and the multipliers are computed afresh. Any that come out negative
have their cuts taken out again, the most negative first. Then the steps above go on from there.

### 2.3 What is kept, and what a step costs

Two things are kept for a working set of $q$ cuts: the multipliers $u$, and the Cholesky factor $R$
of the matrix of inner products of its normals,

$$
A_W A_W^\top = R^\top R, \qquad R \text{ upper triangular}, \enspace q \times q .
$$

That is all a step needs:

* **Split.** With $g = A_W a_p$, the inner products of the new normal with the working set's, one
  triangular solve gives $c = R^{-\top}g$, the new normal's components along the working set's
  normals made orthonormal. Then $\Vert e\Vert^2 = \Vert a_p\Vert^2 - \Vert c\Vert^2$, and a second
  solve gives $r = R^{-1}c$.
* **A cut joins:** $R$ gains the column $c$ and the diagonal entry $\Vert e\Vert$.
* **A cut leaves:** its column is deleted, and Givens rotations of neighbouring rows make $R$
  triangular again.

Each costs about $q^2$ operations. The taps themselves are not needed along the way: the shortfall
follows from $g$ and the multipliers. They are formed, as $A_W^\top u$, when the solve is done.

**Inner products in closed form.** The normals are sampled sinusoids (§2.1), and the inner product
of two of them is a sum that has a closed form:

$$
\sum_{n=0}^{N-1} \lambda\cos(n\omega + \varphi)\thinspace \lambda'\cos(n\omega' + \varphi')
= \frac{\lambda\lambda'}{2}\left[S(\omega - \omega', \varphi - \varphi') + S(\omega + \omega', \varphi + \varphi')\right],
$$

$$
S(\vartheta, \phi) = \sum_{n=0}^{N-1}\cos(n\vartheta + \phi)
= \cos\left(\phi + \tfrac{N-1}{2}\vartheta\right)\frac{\sin(N\vartheta/2)}{\sin(\vartheta/2)} .
$$

So a step's cost does not depend on the number of taps. With 1024 taps and 50 cuts in the working
set, the inner products take a few hundred operations instead of 50,000.

Two details. At $\vartheta = 0$ the sum is $N\cos\phi$. And where $\omega + \omega'$ is past $\pi$
it is taken a whole turn back, which leaves the sum as it was: near a whole turn, the rounding of
$N\vartheta/2$ would spoil its sine.

**Tolerances.** A cut counts as broken when it is short by more than $10^{-10}$. A normal counts as
a combination of the working set's when $\Vert e\Vert^2$ is below $10^{-11}$ of
$\Vert a_p\Vert^2$. It is found as a difference of squares, and below that it is mostly rounding.

**A second form, for few variables.** Working from inner products has a price in precision. Of
two normals that differ by one part in $10^6$, one leaves a remainder $\Vert e\Vert^2$ of one part
in $10^{12}$ of its squared length, which is below the tolerance. So normals as nearly parallel as
that cannot be told apart. Plain FIR designs rarely need them to be. Designs with tails (§3)
sometimes do (§3.8), and they have only a few dozen variables. For them the working set's normals
are also kept in orthonormal form, as the rows of a matrix $Q$ with $A_W = R^\top Q$:

* $c = Qa_p$, and the remainder $e = a_p - Q^\top c$ is formed directly, by taking each row of $Q$
  out of $a_p$ in turn (Gram–Schmidt), twice over, since the first pass leaves a little of each
  behind.
* $\Vert e\Vert^2$ then comes from $e$ itself, and can be trusted down to $10^{-20}$ of
  $\Vert a_p\Vert^2$.
* $h$ is kept up to date along the way, by the steps $te$, and after a solve it is computed afresh
  as $Q^\top R^{-\top}b_W$.
* When a cut leaves, the rotations that restore $R$ are applied to the rows of $Q$ too.

A step then costs $q$ times the number of variables. That is nothing for a few dozen, but for 1024
taps it would be several times slower than the closed form, so plain FIR designs keep to inner
products.

### 2.4 Proving that there is no design

A specification can be infeasible in ways that §1.2 does not catch: usually a ceiling that is too
low for the lead that the floors ask for. The solve of §2.2 proves it in one of two ways, and both
rest on knowing **the most energy a design can have**:

* **Under a ceiling**, $H_{max}^2$. By Parseval's theorem the energy is the mean of $|H|^2$ over
  frequency (§1), and $|H| \le H_{max}$ everywhere. (The code allows the ceiling its limit of
  violation, §2.7.)
* **In any case**, $10^{16}$. With coefficients of $10^8$, rounding leaves the constraints barely
  within their limits, and beyond that it breaks them. No such design is looked for. (For a design
  with tails this is the energy of the scaled variables of §3.4.)

**The energy alone.** The working set's energy is a lower bound on the optimum (§2.2). As soon as
it passes the most a design can have, there is no design. This is the usual proof when a ceiling is
far too low, and it is quick: the very first solve, of the floors alone, often asks for more than
$H_{max}^2$. (The bound is used in a form that rounding cannot spoil: for *any* multipliers
$u \ge 0$, $2\thinspace b\cdot u - \Vert A^\top u\Vert^2$ is at most the optimum's energy.)

**A cut that cannot be brought in.** In case 5 of §2.2, $a_p = A_W^\top r$ with no entry of $r$
positive, and $h$ breaks cut $p$. Any $h'$ that satisfied the working set's cuts would have

$$
a_p\cdot h' = \sum_i r_i\thinspace a_i\cdot h' \le \sum_i r_i b_i = a_p\cdot h \lt b_p ,
$$

so none satisfies cut $p$ as well. In floating point the remainder $e = a_p - A_W^\top r$ is
seldom exactly zero, and the argument proves less: an $h'$ that satisfies them all must have
$e\cdot h' \ge \gamma$, where $\gamma = b_p - \sum_i r_ib_i$, and so an energy of at least
$\gamma^2/\Vert e\Vert^2$. That is a proof of infeasibility if it exceeds the most a design can
have. This is the proof when a ceiling is only a little too low, so that the energy stays within
$H_{max}^2$: 64 taps at $f_{lo} = 0.01$, $f_{hi} = 0.05$ and $\theta = 30^\circ$ can do with
$H_{max} = 3.5445$ and no less, and are reported infeasible below it.

If the energy bound falls short, nothing is proven, and the outcome is `Numerical`, not
`Infeasible` (§2.8). Two taps with a phase floor at $f = 10^{-8}$ are an example. A design exists,
with coefficients of about $10^7$, but its cuts are too nearly parallel for their inner products
to tell apart, and all that the solve can show is that the energy must be at least $10^{13}$.

### 2.5 Grids on FFT bins

A grid has a *density* $d$, the largest allowed value of $N\Delta\omega$: the number of taps times
the spacing. In a band, the grid is the band's two ends plus the frequencies $\pi i/K$ between them,
where

$$
K = \mathrm{nextpow2}\left\lceil N\pi/d \right\rceil .
$$

Those frequencies are bins of an FFT of length $2K$, so one real FFT of the zero-padded taps (by
the `realfft` crate) gives $H$ at all of them. The grids of the three constraints differ in density
(§2.6), but $K$ is always a power of two, so every grid's bins are among those of the densest, and
one FFT serves all three. It is used when it is cheaper than summing each point directly, taken as
$\text{points}\times N \gt 8K$. A band too narrow to hold a minimum number of bins gets that many
even steps instead.

* **The first cuts** are on the two floors only, evenly spaced and at most $\pi/N$ apart, with at
  least four steps in a band. That is about as close together as the points where a floor binds in
  the end, so most of the working set is in place from the start. They are made as for a response
  of 1, which only matters to the phase cuts' scale (§2.1).
* **Check grids** have $d = 1$ and at least 10 steps in a band while dragging (*coarse*), and
  $d = 0.25$ and at least 100 steps for final designs (*fine*). They are built once and kept from
  round to round.

With a delay, $N + t_d$ replaces $N$ throughout (§2.6), and each FFT bin is multiplied by
$e^{-j\omega t_d}$.

### 2.6 How dense the check grids must be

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

* **The gain and phase grids** are each made denser by $\sqrt{\max|H|}$ over their own check
  points, up to 32 times. That keeps the possible dip the same as for $|H| = 1$. With tails (§3)
  both go by the gain grid's, which includes the junction at $\omega_{lo}$, where $|H|$ can be
  large: the phase grid ends at a logarithm, where $|H|$ has no bound, and is crowded there anyway
  (§3.8).
* **The ceiling grid** is used as it is: on it $|H| \le H_{max}$, and the violation is measured
  relative to $H_{max}$.

$\max|H|$ is measured in every round. When it calls for a grid more than 1.5 times denser than it
is, the grids are rebuilt before the round's check.

**With a delay**, $H_d$ is not a trigonometric polynomial. But Bernstein's inequality also holds for
any bounded sum of complex exponentials with frequencies up to $N - 1 + t_d$, so $N + t_d$ takes the
place of $N$.

### 2.7 A round's new cuts

Each constraint has a violation, positive where it is broken:

$$
v_a = 1 - \mathrm{Re}\thinspace H, \qquad
v_p = \arcsin\frac{\mathrm{Re}(e^{j(\pi/2-\theta)}H)}{|H|}, \qquad
v_m = \frac{|H|}{H_{max}} - 1 .
$$

$v_p$ is the angle by which the phase falls short of $\theta$, in degrees. Each has a **limit**:
$10^{-5}$ for $v_a$ and $v_m$, and $0.001^\circ$ for $v_p$. Coarse designs allow ten times as much,
which spares them the last rounds. Below, violations are counted in units of their limits, so that
the three kinds can be compared.

One case needs care. At the origin $H$ has no phase, and breaks nothing: the phase floor is the
half-plane of §1.1, and the origin is in it. But there $v_p$ is the quotient of two rounding
errors, and can come out as any angle. So where $|H|$ is below $10^{-6}$, both $v_p$ and the phase
cut's scale (§2.1) take $10^{-6}$ in its place. (This happens: with tails the phase floor has two
cuts at a frequency, §3.8, and an early round in which both bind holds $H$ at exactly zero there.
Measured as an angle, that looked like a violation which no cut could mend, and the exchange made
the same cut every round until it gave up.)

**Peaks.** On each check grid, every local maximum of the violation is a candidate. The true peak
usually lies between grid points, so a parabola is fitted through three points: the maximum, at
$x_1$ with violation $y_1$, and its two neighbours, at $x_0$ and $x_2$ with violations $y_0$ and
$y_2$. With $d_0 = x_1 - x_0$ and $d_2 = x_1 - x_2$, the parabola's vertex is at

$$
x_v = x_1 - \frac12\thinspace \frac{d_0^2(y_1-y_2) - d_2^2(y_1-y_0)}{d_0(y_1-y_2) - d_2(y_1-y_0)},
$$

clamped to $[x_0, x_2]$. The parabola is only a guess at the peak. The violation is a wave with
crests thousands of limits high, and three points on a crest can put its top too low by a part of
how far it falls between them. So the candidate is pursued if $y_1$ or the parabola's value at the
vertex comes within a margin of the round's threshold (below), the margin being a quarter of the
fall from $y_1$ to the lower neighbour.

* **Coarse designs** cut at the vertex if the violation there, evaluated exactly, exceeds the
  threshold, and otherwise at the grid point if it does. An unchecked vertex could make the method
  cycle.
* **Fine designs** search between the neighbours for the true peak by Brent's method: steps to the
  vertex of the parabola through the best three points so far, with golden-section steps where
  those would not do. It stops within $10^{-5}$ of the bracket's width, or after 30 evaluations,
  and cuts there if the violation exceeds the threshold.

The cut is made for the response at the peak: a ceiling cut takes its direction $\psi$ from there,
and a phase cut its scale (§2.1).

**Leaving the floors' small violations for later.** The first rounds break the floors by thousands
of limits. Bringing every small violation to its limit at that stage is wasted work, because the
next round moves the response by far more. So each round sets a threshold, a fraction of the
floors' worst violation and never less than 1 (the limit itself):

* only the floors' peaks above the threshold get cuts;
* the next solve (§2.2) leaves alone any floor's cut that is broken by less than a quarter of the
  threshold.

As the worst violation falls, so does the threshold, and the last rounds work to the limits
themselves: every cut holds to within a quarter of its limit, and every check point to within its
limit. The fraction is 1/20 for a plain design and 1/5 for one with tails, which has few variables,
so that its solves are cheap, and tails that make every look at the response between grid points
dear.

What the rule saves depends on the design. For most it is little. For the 1024 taps of §2.8 with
$f_{hi} = 0.2$ it is a fifth of a final design's time. With $f_{hi} = 0.5$, where the floors bind
at 500 frequencies, it is two fifths, and three quarters while dragging.

**The ceiling is never left for later.** Every ceiling peak above its limit gets a cut, and every
solve holds the ceiling's cuts to a quarter of their limit. A ceiling cut depends on where the
response is (§2.1), so one that is put off has to be made again later for another direction.
Putting them off made designs with a ceiling near the least feasible take twice as long.

**The furthest point on the wrong side.** One more cut is made on the phase floor, at the check
point where $\mathrm{Re}(e^{j(\pi/2-\theta)}H)$ is largest relative to $\max(1, |H|)$, if that
exceeds $10^{-3}$ and the point has no phase cut yet. (That quantity is how far $H$ stands on the
wrong side of the floor's line. With tails the second cut's line counts as well, §3.8.) It need
not be at a peak of $v_p$. The angle $v_p$ does not grow with $|H|$, so where an early response
crosses the origin inside the phase band, $v_p$ peaks at the crossing, however small $|H|$ is there
and however far $H$ strays elsewhere. Cutting at the crossing alone only moves it a little each
round. The point where $H$ is furthest on the wrong side is the one whose cut removes the crossing.

**No cut is dropped.** A cut that does not bind costs almost nothing: it is outside the working
set, and takes one inner product with the taps in each pass over the cuts (§2.2). And it earns its
keep. Where a constraint binds at an isolated frequency, each round's cut lands closer to it than
the last, and the cuts on either side close in on it round by round. If the cuts that do not bind
at the moment were dropped, the neighbours of a binding point would go, and later rounds would
have to find them again.

### 2.8 Stopping, failures, accuracy and speed

The exchange stops when a round finds no peak above the limits. Otherwise there are three ways to
fail:

* **`Infeasible`**: no filter meets the specification, by §1.2 or by one of the proofs of §2.4.
* **`Numerical`**: a solve that makes no headway. It ends at a cut that cannot be brought in without
  a proof that none can (§2.4), or it is still bringing cuts in after 20 passes that did not raise
  the energy. Either way rounding has the upper hand, on normals that are all but dependent. That
  happens at the very edge of feasibility, and where the coefficients are huge: few taps with a
  steep phase floor at very low frequency.
* **`Numerical`** again: the round cap. The design is still changing after 100 rounds.

A failure is never a design that breaks its constraints. Whatever `design` returns has been checked
on the grids of §2.5.

**How well the constraints hold.** Between check points a constraint can be broken by more than
its limit. Over 1200 random specifications, with 2 to 1024 taps, each designed plain and as the
limit of §3 (about two thirds are feasible), the worst violation found on a sweep of 12,000 other
frequencies was:

| | final | while dragging |
|---|---|---|
| plain designs | 1.0 limits | 11 of their limits; over 2 in 1.5% of designs |
| with tails | 1.0 limits | 6 of their limits; over 2 in 0.5% of designs |

**How much work it is.** Final designs at $f_{lo} = 0.01$, $f_{hi} = 0.05$ and $\theta = 30^\circ$:

| taps | rounds | cuts made | in the working set | steps |
|---|---|---|---|---|
| 64 | 6 | 20 | 6 | 22 |
| 256 | 8 | 56 | 15 | 230 |
| 1024 | 7 | 155 | 55 | 760 |

A wide phase band binds at many more frequencies: with 1024 taps, $f_{lo} = 0.05$,
$f_{hi} = 0.5$ and $\theta = 20^\circ$, the working set holds 515 cuts, of 910 made in 6 rounds,
and the solves take 10,700 steps.

**Time.** One design, in milliseconds on one core:

| taps | specification | dragging | final |
|---|---|---|---|
| 64 | $f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$, $t_d = 1$ | 0.1 | 0.5 |
| 256 | the same, $t_d = 0$ | 0.7 | 3 |
| 256 | $f_{lo} = 0.01$, $f_{hi} = 0.1$, $\theta = 45^\circ$, $H_{max} = 10$, $t_d = 0.5$ | 19 | 38 |
| 1024 | $f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$ | 7 | 23 |
| 1024 | the same, $H_{max} = 5$ | 16 | 53 |
| 1024 | the same, $H_{max} = 3.1$ | 240 | 450 |
| 1024 | $f_{lo} = 0.02$, $f_{hi} = 0.2$, $\theta = 45^\circ$ | 70 | 140 |
| 1024 | $f_{lo} = 0.05$, $f_{hi} = 0.5$, $\theta = 20^\circ$ | 150 | 1000 |

A step costs about the square of the working set's size, so wide phase bands cost the most. So do
ceilings close to the least that is feasible (2.9 for the 1024 taps of the table), where the
ceiling binds over much of the axis. An interior-point solver that took each round's problem from
nothing, with the ceiling as a second-order cone, needed 3 to 200 times as long on these: 43
seconds for the last row's final design, and 62 for the one at $H_{max} = 3.1$.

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
why (§3.2 to §3.5), how many coefficients go before them (§3.6), and how they enter the method of
§2 (§3.7 and §3.8).

### 3.1 The model

The limit is described by coefficients $c[0], c[1], \dots$ on a basis chosen in §3.4. Until then
they can be read as taps. The model is

$$
c[n] \text{ free for } n \lt N, \qquad
c[n] = \sum_i a_i\thinspace t_i[n] \text{ for } n \ge N,
$$

where each $t_i$ is a tail and $a_i$ is its amplitude. The unknowns are the $N$ coefficients and
the amplitudes: a few dozen numbers in all. The energy is quadratic in them, and every constraint
at a frequency is still a cut that is linear in them, so the method of §2 applies as it stands.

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
at $f_{lo} = 0.01$, $f_{hi} = 0.05$ and $\theta = 30^\circ$, 12 give 1.48402 and 24 give 1.48401,
against 1.484006 from 96. (A design's limits of violation fix its energy to about one part in
$10^5$, §2.7.) And if the order is varied, the energy at a fixed number of coefficients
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
  $1/r$, which can be far below the absolute tolerances of §2.3. So the design is made with
  $A/\sqrt r$, whose coefficients are $\sqrt r$ times the true ones, and its solution is scaled
  back.
*  **Grids.** $A\thinspace C$ is a trigonometric polynomial of degree $N$ in $\phi$, so $N + 1$
  replaces $N$ in the grid spacing (§2.5). The delay's factor $e^{-j\omega t_d}$ is not smooth in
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
1.5, the energies of the table below are four to ten times less accurate, or worse.

**What they gain.** Energy error with 32 coefficients and power laws only, and with 24 coefficients
and decaying tails as well:

| phase band | power laws only | with decaying tails |
|---|---|---|
| 0.1% wide ($f_{lo} = 0.01$, $\theta = 45^\circ$) | 2.7% | 0.002% |
| 1% wide | 1.2% | 0.009% |
| 10% wide ($\theta = 30^\circ$) | 0.05% | 0.001% |
| 300 to 1 ($f_{hi} = 0.3$, $\theta = 45^\circ$) | 0.23% | 0.006% |
| 3000 to 1 | 2.5% | below 0.001% |
| $10^5$ to 1 ($f_{hi} = 0.1$, $\theta = 30^\circ$) | 17% | 0.004% |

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

**Accuracy.** Over 920 feasible specifications, the energy's error against the best estimate (the
least that 12, 16, 24, 32, 48, 64 or 96 coefficients give) is:

| | dragging | final |
|---|---|---|
| no ceiling, half within | 0.001% | 0.002% |
| no ceiling, nine in ten within | 0.01% | 0.01% |
| no ceiling, worst | 0.9% | 0.5% |
| ceiling, half within | 0.14% | 0.05% |
| ceiling, nine in ten within | 0.6% | 0.5% |
| ceiling, worst | 2.8% | 4.9% |

The specifications are every combination of $f_{lo}$ from $10^{-8}$ to 0.15, phase bands from 0.1%
wide to $10^6$ to 1 (with $f_{hi}$ up to 0.75), $\theta$ from $0.5^\circ$ to $85^\circ$, no
ceiling or one of 1.5 or 4 times $\sec\theta$, and delays of 0 and 1.5, less those that are
infeasible. About 1% of them fail (§3.8). The worst cases are bands 0.1% wide at
$\theta = 85^\circ$ under a ceiling, where the energy does not even fall steadily as coefficients
are added: which tails are dropped (§3.7) changes with their number. Left out of the table are
wide bands (25 to 1 and more) with a delay of 1.5. Without a ceiling they are within 0.08% for
nine in ten and 1.5% at worst, and under one within 1.1% and 3.9%.

**Time.** One design, in milliseconds on one core:

| specification | dragging | final |
|---|---|---|
| $f_{lo} = 0.01$, $f_{hi} = 0.05$, $\theta = 30^\circ$ | 2 | 5 |
| the same, $H_{max} = 3.5$ | 7 | 30 |
| a band 1% wide | 4 | 12 |
| a band 3000 to 1 | 3 | 13 |
| a band $10^5$ to 1 | 6 | 25 |

More coefficients cost more than they gain. Each doubling takes two to three times as long, and far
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
$a^\top G a = \Vert u\Vert^2$, so in the variables $(c[0], \dots, c[N-1], u)$ the energy is a plain
sum of squares again, which is what §2.2 minimizes. A cut's coefficients on the tails become
$L^{-1}$ times what they were. These normals are not sampled sinusoids, so their inner products
have no closed form. With so few variables that does not matter, and the working set is kept in
its second form (§2.3).

**Dropping.** The power laws are factored first, in order of $s$, and then the decaying tails, and
a tail that is numerically a combination of those before it is dropped. That is decided by what is
left of its diagonal entry after the earlier tails are projected out. A tail is kept if the
remainder is above $10^{-8}$ of the entry, so that the tail is at least $10^{-4}$ radians from the
span of the others, and above $10^{-13}$, which is clear of the rounding in $T_s$ (§4.1). Decaying
tails with neighbouring rates are close to each other, so a few of them usually go.

### 3.8 Safeguards for tails

**The second phase cut.** Over infinite sequences, the problem has a second, much cheaper family of
solutions. In it $H$ *jumps* at $\omega_{lo}$ and then points along $-e^{j\theta}$ on part of the
phase band, which the half-plane of §1.1 allows. At $f_{lo} = 0.01$, $f_{hi} = 0.05$ and
$\theta = 30^\circ$ its energy is about 0.036, against 1.484 for the true limit.

No FIR filter can approach that family. A finite filter's response is continuous, so it must satisfy
both floors at $\omega_{lo}$ itself, and that keeps every finite filter a fixed distance from the
jump. The FIR optimum therefore converges to the continuous solution, not the cheap one (a
Lavrentiev gap). The tails cannot make the jump either: the cusp at $\omega_{lo}$ is continuous.
(Tails of too low an order there could come close enough to slip into the cheap family, and did.)
As a guard, designs with tails still make a second cut at each phase point,
$\mathrm{Re}(e^{-j\theta}H) \ge 0$, which keeps $H$ on the $+e^{j\theta}$ side of the origin. The
two cuts together confine the phase to $[\theta, \theta + \pi/2]$. The true limit satisfies the new
cut anyway, since on the phase band it lies along $+e^{j\theta}$ with $|H| \ge 1$. The violation
$v_p$ of §2.7 becomes the larger of the angle below $\theta$ and the angle beyond
$\theta + 90^\circ$.

**Only the orders that occur.** A power law of an order the optimum does not have is not harmless.
One that is singular enough can break a constraint closer to its edge than any check point, and gain
energy by it. The $m = 0$ term of §3.3 is the example: offered to the solver, it is taken up with
the sign that breaks the phase floor closer to $\omega_{lo}$ than the nearest check point, and the
energy falls by 0.01% at $\theta = 30^\circ$ and 5% at $60^\circ$. Decaying tails carry no such
risk: their responses are smooth.

**Grids for tails.** A design with tails starts from a grid of density 2 on each floor (§2.5),
with the last two of the additions below, and the exchange fills in where needed. Its check grids
have all three.

*  **At the band edges**, where the power laws are singular, points crowd each end of every band:
  at distances from the end that shrink by a fixed ratio, from the band's width down to $10^{-8}$
  of it. The ratio is 1 plus the grid's density, and between 1.25, as for a final design, and 2.
  Near an edge the response varies with the logarithm of the distance, and a peak of the violation
  can hide between points that are far apart on that scale: at a ratio of $\sqrt{10}$, final
  designs were found to exceed a ceiling by up to a thousandth just above $\omega_{hi}$, a hundred
  times the limit. The ceiling's grid is split at every band edge, so that it crowds both sides of
  each.
*  **At a logarithm**, no point comes within a hair of the singularity: $2\times10^{-10}$ of its
  distance from the nearer end of the warped axis, which is about that fraction of its true
  frequency. Points that would are moved out to that distance, on the band's side, which keeps the
  grid in order however narrow the band.
*  **Around a close pair** (§3.5), the tails' responses vary with the distance $d$ from the pair's
  midpoint, in proportion to $d$. So on either side of the midpoint there are points at distances
  that grow by the ratio $1 + \text{density}/2$, from a quarter of half the pair's separation (or
  $10^{-9}$ if that is more) out to $2/(N+1)$, where the ordinary grid is as dense.

**Where the limit fails.** In a wide phase band the response grows as a power of frequency, by a
factor of about $\rho^{2\theta/\pi}$ from one edge to the other, and the coefficients must cancel
almost completely to hold the gain floor at the low end. That makes the working set's normals very
nearly dependent, which is what the second form of the working set is for (§2.3). With it, and
with $f_{hi} = 0.3$, bands of $10^7$ to 1 work at $\theta = 30^\circ$ and $60^\circ$, and at
$85^\circ$ bands up to $3\times10^5$ to 1, beyond which the energy passes the $10^{16}$ of §2.4.
(From inner products alone they fail from $5\times10^5$ to 1 at $30^\circ$, from 5000 to 1 at
$60^\circ$ and from 300 to 1 at $85^\circ$.) Where a limit fails, the GUI draws none. A delay of
a sample or more brings that on sooner, the more so the higher the band reaches: making up a delay
of several samples near Nyquist takes more energy than §2.4 allows.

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
