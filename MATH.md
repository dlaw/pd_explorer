# The mathematics of pd_explorer

pd_explorer designs digital filters for the forward path of a feedback loop: unity gain or more at
low frequency, robust stability against a class of plants from there up, and as little noise as
possible. This note explains the mathematics in `src/design.rs` and the modules under `src/design/`:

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
Nyquist, $f = \omega/\pi$. The filter is followed by a delay of $t_d \ge 0$ samples, which need not
be a whole number, and $H_d(\omega) = e^{-j\omega t_d}H(\omega)$ is the response of the two
together.

---

## 1. The design problem

A design is specified by:

* the frequency $\omega_c$ up to which the gain is held, between 0 and $\pi$ ($f_c$ in the GUI);
* a stability margin $k = \sin\theta$, with $\theta$ between 0 and $\pi/2$;
* a number $J \gt 0$, which bounds the gain of the plants;
* an optional gain ceiling $H_{max}$;
* the delay $t_d$.

The design minimizes the energy

$$
E = \sum_n h[n]^2
$$

subject to three constraints:

| constraint | where | condition |
|---|---|---|
| gain floor | $0 \le \omega \le \omega_c$ | $\mathrm{Re}\thinspace H_d(\omega) \ge 1$ |
| robust stability | $\omega_c \le \omega \le \pi$ | $\lvert 1 + G\thinspace H_d(\omega)\rvert \ge k$ for every plant response $G$ with $\mathrm{Im}\thinspace G \lt 0$ and $\lvert G\rvert \lt 1/(Jf^2)$ |
| ceiling | all $\omega$ | $\lvert H(\omega)\rvert \le H_{max}$ |

The first two apply to $H_d$, so the filter must make up the delay's phase lag $\omega t_d$ with
extra lead. The ceiling is the same for both, since $|H_d| = |H|$.

By Parseval's theorem, $E$ is also the mean of $|H|^2$ over frequency, which is the filter's power
gain for white noise. So the design is the quietest causal filter that, after the delay, keeps an
in-phase gain of at least 1 up to $\omega_c$ and from there on is stable, with a margin, in a loop
with any plant of the class.

### 1.1 What robust stability allows

At one frequency write $c = Jf^2$, the reciprocal of the plants' largest gain, and
$u = H_d/c$. The products $GH_d$ fill a half-disc: its radius is $|u|$, and it lies on the
clockwise side of the line through the origin and $u$. The constraint says that this half-disc
stays at least $k$ away from the point $-1$. With $\phi$ the phase of $u$, there are three ways for
that to hold.

* **The cone.** The line of the half-disc's straight edge passes $-1$ at the distance
  $\sin\phi$, whatever the radius. So any gain is allowed if $\sin\phi \ge k$: a phase between
  $\theta$ and $180^\circ - \theta$.
* **The disc.** A half-disc of radius $1 - k$ or less does not reach, whichever way it faces. So
  any phase is allowed if $|H_d| \le (1-k)c$.
* **The fillets.** Between the two, with the phase a little outside the cone but still above the
  real axis, the nearest point of the half-disc to $-1$ is an end of its straight edge, and the
  gain can be somewhat more than the disc's. For $0 \le \phi \lt \theta$ the condition is
  $|H_d - c| \ge kc$: the response is outside the disc of radius $kc$ about the real point $+c$,
  on the origin's side of it. That disc touches the disc of the last paragraph at the real point
  $(1-k)c$, and the cone's edge, the ray at the angle $\theta$, touches it at the gain
  $c\cos\theta$. The stretch of its circle between those two points is the *lower fillet*. There
  is a mirror image of it at the cone's far edge.

The least value of $|1 + GH_d|$ over the plants, the margin that a response has, is the distance
from $-1$ to the half-disc:

$$
\mu(u) =
\begin{cases}
1 - |u| & \mathrm{Im}\thinspace u \le 0, \\
\sin\phi & \mathrm{Im}\thinspace u \gt 0,\enspace |u| \ge |\cos\phi|, \\
\lvert u \mp 1\rvert & \mathrm{Im}\thinspace u \gt 0,\enspace |u| \lt |\cos\phi| ,
\end{cases}
$$

with the sign that makes it the distance to the nearer of $\pm 1$. (Below the real axis, where the
half-disc reaches past $-1$ once $|u| \gt 1$, this counts the margin as negative by how far it
reaches. That gives the solver a slope to follow.) Robust stability is $\mu(H_d/c) \ge k$:
`margin` in the code.

Read the other way, a response of gain $g$ must lead by at least

$$
\phi_{min}(g) =
\begin{cases}
\theta & g \ge c\cos\theta, \\
\arccos\dfrac{(g/c)^2 + 1 - k^2}{2\thinspace g/c} & (1-k)c \lt g \lt c\cos\theta, \\
\text{nothing} & g \le (1-k)c ,
\end{cases}
$$

which falls from $\theta$ to 0 across the fillet. Across the fillet the gain is between 1 and
$\sqrt{(1+k)/(1-k)}$ times the disc's radius: 1.7 times at $\theta = 30^\circ$.

The GUI shades the fillet on both plots. On the gain plot it is the band between the disc's
radius $(1-k)Jf^2$ and $c\cos\theta$, both of slope 2: brightest at the disc's radius, fading to
nothing where the cone's edge takes over. On the phase plot it is the band between $\theta$
and 0, from $f_c$ to Nyquist: brightest at $\theta$, fading to nothing at 0. Both fade evenly
with the distance round the fillet's arc (`fillet`), so a point of the fillet is as far across
one band as across the other.

### 1.2 What a design looks like

The disc grows as $f^2$ and the gain floor does not, so the constraints act in sequence.

* **At $\omega_c$** both the gain floor and stability apply, and three cases follow from how large
  the disc is there. Write $c_c = Jf_c^2$.

  | case | the least response that keeps both |
  |---|---|
  | $(1-k^2)\thinspace c_c \le 1$ | the *corner* $\sec\theta\thinspace e^{j\theta}$, on the cone's edge |
  | $(1-k)\thinspace c_c \lt 1 \lt (1-k^2)\thinspace c_c$ | the point of the lower fillet whose real part is 1 |
  | $(1-k)\thinspace c_c \ge 1$ | 1, which is within the disc |

  (`Spec::corner`.) In the third case stability asks for no lead at all at $\omega_c$, and less
  and less above it.
* **Above $\omega_c$, in the cone,** the response has to lead by $\theta$. Lead costs gain: a
  phase held at $\theta$ goes with a gain that rises as $\omega^{2\theta/\pi}$ (Bode's relation).
* **The disc catches up,** since it grows as $\omega^2$. Where the gain is down to
  $\sqrt{(1+k)/(1-k)}$ times the disc's radius the response leaves the cone's edge for the lower
  fillet, and its lead falls from $\theta$ towards 0 as the disc's radius comes up to its gain.
* **It need not stop at the fillet's end.** The disc's circle carries on from there, and a
  design can run along it, its gain at the disc's radius and its phase now below zero. One with
  a delay to make up does, for a while (§3.3).
* **Within the disc** nothing holds it but the ceiling, and it falls away.

Setting the two growth laws equal gives a first guess at where the response comes within the
disc, from the corner's gain $g_c$:

$$
\omega_x \approx \omega_c\left(\frac{g_c}{(1-k)\thinspace c_c}\right)^{1/(2 - 2\theta/\pi)} .
$$

It ignores the delay, whose lag the filter must also make up. The code uses it only to place the
warped axis of §3.4.

### 1.3 One passage

The stable region is a union of parts, and nothing in §1.1 stops a response from moving between
them more than once. The solver assumes that it does not: a design is in the upper half-plane,
in the cone or under the lower fillet, up to some frequency $\omega_o$, and within the disc from
there on. $\omega_o$ is where the design *goes over*. It is not specified: the solver finds it
(§2.2).

Precisely, the solver holds a response to the *upper parts* up to $\omega_o$, and to the disc
from $\omega_o$ on. The upper parts are the points above the real axis that are outside the set
$S$: the disc of radius $kc$ about $+c$ together with everything behind it as seen from the
origin. $S$ is the region below the cone's edge and beyond the lower fillet.

Two things follow.

* **The far edge is not a constraint of its own.** The upper parts stop at the cone's far edge,
  $180^\circ - \theta$, but the solver's cuts (§2.1) do not hold a response back from it. A design
  of least energy leads by no more than it must, and none has been seen to come near: in the nine
  designs that §2.9 takes apart, the phase is never more than about $10^\circ$ above $\theta$. If one
  did cross it, the design would not be accepted, because what the solver checks is the margin
  $\mu$ itself.
* **Once within the disc, a response stays there.** That too is the solver's doing, and not the
  constraint's. A real filter's response at Nyquist is real, so after a delay of $t_d$ samples
  it has the phase $-\pi t_d$ there, or $\pi - \pi t_d$. For a delay that is not a whole number
  one of those can be inside the cone, where any gain is stable: a response could leave the
  disc again for the far side of the cone on its way up to Nyquist. The solver's cuts do not
  let it. In a search with another program for designs that do so, at delays between 0.1 and
  1.5 samples, none was found with less energy than those of one passage.
* **What a check accepts is wider than what the cuts allow.** A response that is robustly stable
  at a frequency passes there, in whichever part it is. So every design that the solver returns
  is robustly stable, to the tolerance of §2.7, whether or not it kept to one passage. The
  assumption only decides which cut is made where a response fails.

§2.9 compares the outcome with a search over $\omega_o$ that makes no use of this solver.

### 1.4 What is convex, and what follows from what is not

* **Gain floor.** $\mathrm{Re}\thinspace H_d(\omega)$ is linear in the taps. Each frequency gives
  one linear inequality.
* **Ceiling.** $|H| \le H_{max}$ keeps $H$ in a disc. A disc is the intersection of the
  half-planes that touch it, $\mathrm{Re}(e^{-j\psi}H) \le H_{max}$ for every direction $\psi$,
  and each of those is linear in the taps.
* **Stability.** The disc of §1.1 is convex, and so is the cone. Their union with the fillets is
  not, and nor are the upper parts: they are the complement of the convex set $S$.

With the first two alone the problem would be convex, with one optimum that a solver can
certify. With the third it is not, and two guarantees go:

* **The optimum is a local one.** For a given $\omega_o$ the solver replaces the upper parts by
  half-planes inside them, solves that convex problem exactly, and repeats (§2.2). The energy
  falls at every repeat, and the designs keep every constraint, but nothing proves that no other
  design has less energy. §2.9 gives the evidence that none does.
* **`Infeasible` means that no design was found.** The solver can prove that a set of cuts has
  no solution (§2.5). Of the gain floor and the ceiling that proves there is no design. Of cuts
  that were chosen inside the stable region it proves nothing about the region.

One specification is ruled out before any design is attempted: a ceiling below the gain of the
least response at $\omega_c$ (§1.2).

Feasibility is otherwise a matter of whether the disc catches up in time. Up to where the
response comes within the disc, the filter has to lead by the delay's lag on top of the phase
that stability asks for, and that costs gain, steeply so as the delay and the frequency grow.
The gain must still fit within the disc from there on (§1.3), whose radius is $(1-k)J$ at the
most. At $f_c = 0.1$, $\theta = 30^\circ$ and a disc of radius 1 at $f = 0.3$, 16 taps have a
design for a delay of 0.26 samples, whose gain at Nyquist is nine tenths of the disc's radius
there, and are given none for 0.2625. 64 taps are given one up to 0.2875, 256 up to 0.295, and
the limit of §3 up to 0.2975, with a gain at Nyquist of 0.97 of the radius. Nothing is given
one at 0.3.

---

## 2. Finite filters: an exchange of cuts, repeated

Each constraint must hold at every frequency in its band, which is infinitely many conditions on
the $N$ taps. At the optimum only a few of them *bind*, that is, hold with equality. The design is
found by collecting those few.

At a single frequency each constraint is one or two linear inequalities on the taps, here called
**cuts** (§2.1). The stable region's are chosen by an **anchor**: an earlier design. Given an
anchor, the method keeps a list of cuts and repeats one round, an *exchange*:

1. **Solve.** Find the taps of least energy that satisfy every cut on the list (§2.4).
2. **Check.** Evaluate that filter's response on dense *check grids*, and find where each constraint
   is still broken (§2.6, §2.7).
3. **Cut.** Add a cut at each peak of the violation. If no peak is beyond its limit, the taps are
   a design.

The design then becomes the anchor, the stable region's cuts are made again for it, and the
exchange goes on. That is repeated until the energy stops falling (§2.2).

Designs are made at two levels. A **coarse** design is a quick one, made while a parameter is being
dragged in the GUI. A **fine** design is the final one, made when it is released. They differ in the
density of their check grids (§2.6), in how much violation they allow, in how they refine a peak
(both §2.7) and in how often they are made again from themselves (§2.2).

### 2.1 Cuts

A cut is an inequality $a\cdot h \ge b$, where $a\cdot h$ is the sum of $a[n]h[n]$ over the taps.
The vector $a$ is the cut's *normal*. All cuts have one form: for a complex number $\kappa$,

$$
\mathrm{Re}\left(\kappa\thinspace H_d(\omega)\right) = \sum_n h[n]\thinspace |\kappa|\cos\left((n + t_d)\omega - \arg\kappa\right) \ge b ,
$$

a half-plane for the response. (The ceiling's is of $H$, without the delay.)

| cut | at $\omega$ it says | $\kappa$ | $b$ |
|---|---|---|---|
| gain floor | $\mathrm{Re}\thinspace H_d \ge 1$ | 1 | 1 |
| ceiling | $\mathrm{Re}(e^{-j\psi}H) \le H_{max}$ | $-e^{-j\psi}/H_{max}$ | $-1$ |
| disc | $\mathrm{Re}(e^{-j\psi}H_d) \le (1-k)c$ | $-e^{-j\psi}/c$ | $-(1-k)$ |
| tangent | $\mathrm{Re}(e^{-j\psi}(H_d - c)) \ge kc$ | $e^{-j\psi}/s$ | $(k + \cos\psi)\thinspace c/s$ |
| axis | $\mathrm{Im}\thinspace H_d \ge 0$ | $-j/s$ | 0 |

* **The gain floor** is its constraint exactly.
* **The ceiling and the disc** are discs, the intersection of the half-planes that touch them. A
  cut is one of those half-planes. When a response has gone through the circle at some frequency,
  the cut made there takes $\psi = \arg H$: the half-plane that touches the circle at the point
  nearest to $H$, which is the one that $H$ breaks by the most. If a later response goes through
  the circle elsewhere at the same frequency, it gets another cut there.
* **The tangent and the axis** hold a response to the upper parts (§1.3). The axis cut keeps it
  above the real axis. The tangent cut keeps it out of $S$: it is a half-plane that touches $S$,
  and $S$ is convex, so the half-plane has no point in it. Where it touches is given by the angle
  $\psi$ about the centre $+c$: on the fillet for $\psi$ between $\theta + 90^\circ$ and
  $180^\circ$, and anywhere on the cone's edge at $\psi = \theta + 90^\circ$, where the half-plane
  is the one behind the edge, $\mathrm{Im}(e^{-j\theta}H_d) \ge 0$.
* **Which tangent** is the anchor's choice. With $g$ the anchor's gain at the frequency, the
  half-plane touches the edge of $S$ where the edge has that gain:

$$
\cos\psi = \frac{(g/c)^2 - 1 - k^2}{2k}, \quad\text{held between } -1 \text{ and } -k .
$$

  The lower bound is for a gain within the disc, where the half-plane is
  $\mathrm{Re}\thinspace H_d \le (1-k)c$, and the upper for one at $c\cos\theta$ or more, where
  it is the cone's edge. An anchor in the upper parts is inside its own tangent's half-plane: it
  has the gain of the point of contact and at least its phase, and turning that point about the
  origin, away from $S$, keeps it in the half-plane for half a turn at least, which is as far as
  the upper half-plane goes.
* **Scale.** A cut can be multiplied through by any positive number. Each is scaled so that the
  amount by which a response breaks it reads as that constraint's violation (§2.7): the gain
  floor's as it stands, the ceiling's relative to $H_{max}$, and the stable region's as a margin.
  For the disc that is the division by $c$. For the tangent and the axis it is the division by
  $s = \max(c,\ |H_d|/\cos\theta)$, with the gain that the response has when the cut is made:
  $c$ on the fillet, going over to the gain on the cone's edge, where the margin is an angle.

Without a delay, every cut's normal is a sampled sinusoid, $a[n] = \lambda\cos(n\omega + \varphi)$,
and with one the same, for the phase $\varphi$ takes up $t_d\omega$. §2.4 makes use of that.

### 2.2 A design made from a design

Suppose a design is in hand, the anchor, and that it goes over at $\omega_o$. Then every
frequency has a convex set to hold a response to:

* up to $\omega_o$, the two half-planes of the tangent that the anchor chooses there and of the
  axis;
* from $\omega_o$ on, the disc.

Each set is inside the stable region (but for what lies past the cone's far edge, §1.3), and the
anchor is in every one of them. So the problem with these in place of the stable region is
convex, it has the anchor as a feasible point, and its optimum is a design with no more energy
than the anchor. An exchange finds it. Then that design is the anchor, and so on: **the energy
can only fall**, and every design on the way keeps every constraint.

**Where a design goes over** is read from its response on the stability check grid (`Model::over`).
A design that keeps to one passage is in the upper parts up to some frequency, and within the
disc from some frequency on, and between the two it is in both. $\omega_o$ is the middle of that
stretch. So if the anchor was held within the disc sooner than suits it, it stays above the real
axis for a while after $\omega_o$, and the next $\omega_o$ is later. If it was held to the upper
parts longer than suits it, it has come within the disc before $\omega_o$, and the next is
sooner. Where the disc holds the response 1 at $\omega_c$ (§1.2), $\omega_o$ is $\omega_c$: a
design gains next to nothing by the upper parts there. Where it all but does, with a radius of
0.9 to 1 at $\omega_c$, $\omega_o$ is taken to be no sooner than where the disc's radius is 1.
The response has a gain of 1 or more at $\omega_c$, and "within the disc" is read with some
slack, three limits of violation: a response next to such a disc can pass for within it at
$\omega_c$ itself, and the disc's cut there is at odds with the gain floor's, so that the cuts
have no solution.

**The cuts are made again, not found again.** The gain floor's and the ceiling's cuts are implied
by their constraints and stay as they are. So do the disc's cuts from the new $\omega_o$ on:
each is a half-plane that the disc implies, whatever the anchor, and a response that turns under
the disc is held by all that it has met. (A single cut at a frequency, made again in the
direction of each new anchor, would let the response slip round the circle: where the disc holds
the response from $\omega_c$ on, rounds from nothing made that way do not settle.) The other
cuts of the stable region are replaced by what the new anchor has at their frequency: a disc cut
in the direction of its response if that is now past $\omega_o$, and otherwise its tangent,
with the axis as well unless the cut was a tangent before. The cuts that bound the last design
come first, and start the next solve (§2.4). So a repeat that changes little costs a round or
two.

**Stopping.** A fine design is made again from itself until that lowers its energy by less than
$10^{-6}$ of it, or 40 times. A coarse one stops at $10^{-3}$, or 4 times. Each stage of §2.3
gets 100 rounds in all, and makes do with the last design it reached if they run out. Rounding
and the limits of violation can make a repeat come out a hair above the design before it. Then
that one stands.

### 2.3 The first design, and the others

The argument of §2.2 needs a design to start from. `made` makes one from nothing, and the
design from that, in stages.

**From nothing.** Without an anchor, each round's solution serves as the anchor of the next: it
says where the response now goes over, and with what gain it meets each cut's frequency, and the
stable region's cuts are made again for it every round. Such a solution is not a design, so
nothing here is guaranteed to improve. What makes it work is the choice of tangent by gain: a
response that is far from stable is asked, at each frequency, for the lead that its present gain
needs, and that is a small step from where it is. A response of that kind leaves the upper parts
before it is within the disc, and is taken to go over where it next comes within the disc.

That is done on a short filter, 16 taps or the whole design if it has fewer, and to the coarse
tolerances.

**The ladder.** A short filter can have no design where a longer one has: under a ceiling most
of all, which 16 taps may be unable to keep at any energy. And the rounds from nothing need not
settle. They can go round in a cycle, or settle on going over far too soon, which costs so much
energy that the cuts end with no solution; the more taps, the likelier that is. So if 16 taps
give no first design, other sizes are tried in turn: 24, 32, 48, 64 and so on, each about 1.4
times the last, up to 384 or the design's own taps, and then 12, 8, 6 and 4. Of the 720
random specifications of §2.9's audit, 380 have a design of 512 taps, and for 56 of those 16
taps have none: the fewest taps with a design are 24 for 13 of them, 32 for 6, 64 for 10, 128
for 13, 256 for 10 and 512 for 4.

**A way out under a ceiling.** No design under a ceiling has more energy than $H_{max}^2$ (§2.5).
A first design whose cuts come to call for more is given up at once. That is quick, and it is
not a proof: the tangents among the cuts are the rounds' own choice, and a round on its way to a
design can pass through far more energy than the design has. A design that is lost so is made
another way (below).

**From the first design.** The design itself is made from the first by §2.2, with all its taps
and to the coarse tolerances: a filter of $N$ taps whose first 16 are the first design's is a
design of $N$ taps, so it is a proper anchor. The first cuts are the gain floor's, evenly
spaced, and the anchor's tangents on an even grid up to where it goes over. That is the design
while dragging. **A final design** is made from that one in turn, to the fine tolerances. Made
straight from the first, a final design of many taps starts far from where it ends, and in a
hard case its solves can give out before it has settled: at $\theta = 80^\circ$ and a delay
of 2 samples, 512 taps made that way have 12% more energy, which is more than 256 have.

**From the design of another specification** (`designed`). A design can serve as the anchor of
another specification's, with all the taps from the start. That is done in two cases.

*  **Where the corner is on the fillet,** there are two kinds of design: with the response at
   $\omega_c$ at the corner, and well above it. Either can be where the repeats of §2.2 end, and
   the one that comes of nothing can have several times the energy of the other: at
   $f_c = 0.0175$, $\theta = 37.7^\circ$, the disc's radius 1 at $1.02f_c$, a delay of 1.68
   samples and 8 taps, 47.9 against 13.6. The design for a smaller $J$ is a design of this
   specification too, since it is stable with more plants than it need be. So the design for
   the $J$ that puts the corner where the fillet meets the cone's edge is made as well, and this
   specification's from it, which by §2.2 has no more energy than that. The lesser of the two
   is the design.
*  **Where no design has come of the above,** the design of an easier specification is made, to
   the coarse tolerances, and this one from it: first for a $J$ a tenth greater, then for no
   ceiling, then for nine tenths of the delay, until one of them gives a design. An easier
   specification's design is not a design of this one, but it is near one if there is one, and
   an anchor need only choose the cuts. Under a ceiling this is what finds the design that the
   way out above gave up on: if the design without the ceiling keeps the ceiling, it is the
   design. So the design without the ceiling is itself made by all of these means, where the
   other two are made from nothing only. And next to the edge of what has a design at all it succeeds where the rounds from
   nothing do not: in the example of §1.4 those give 64, 128 and 256 taps a design for delays
   up to 0.28 samples, and this gives them one up to 0.2875, 0.2925 and 0.295.

For a limit (§3) only the second of those is tried, the limit without the ceiling. Over the
400 specifications of §3.6 the other two find no limit that is not found without them, and they
treble the time that a missing limit takes to report.

If no design comes of any of it, the outcome is `Infeasible` or `Numerical` (§2.8).

### 2.4 The least energy within the cuts

Step 1 of a round is the problem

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
   no $h$ satisfies the working set's cuts and cut $p$ together (§2.5).

No step lowers the energy and every full step raises it, so the method cannot go round in
circles: it ends at the optimum.

**Why this method.** An exchange round changes the problem by adding cuts that the last answer
breaks. The dual method starts from exactly that position: the last round's working set, which is
still valid, and broken cuts to bring in. So a round costs only as many steps as it changes the
working set.

**Between rounds** the working set is kept. The new cuts are put straight into it, as far as their
normals are independent of it, and the multipliers are computed afresh. Any that come out negative
have their cuts taken out again, the most negative first. Then the steps above go on from there.
After the cuts are made again for a new anchor (§2.2) the working set is built the same way, from
the cuts that were in it.

**What is kept** for a working set of $q$ cuts is the multipliers $u$ and the Cholesky factor $R$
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
sometimes do, and they have only a few dozen variables. For them the working set's normals are
also kept in orthonormal form, as the rows of a matrix $Q$ with $A_W = R^\top Q$:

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

### 2.5 Cuts with no solution

The solve of §2.4 can show that no taps satisfy the cuts, in one of two ways. Both rest on
knowing **the most energy a design can have**:

* **Under a ceiling**, $H_{max}^2$. By Parseval's theorem the energy is the mean of $|H|^2$ over
  frequency (§1), and $|H| \le H_{max}$ everywhere. (The code allows the ceiling its limit of
  violation, §2.7.) This bound is used where every cut is one that all designs keep (the gain
  floor's, the ceiling's, and the disc's where the disc holds the response from $\omega_c$ on),
  and in a first design from nothing, as a way out (§2.3). A design made from another has
  tangents that the other chose, and does without it.
* **In any case**, $10^{16}$. With coefficients of $10^8$, rounding leaves the constraints barely
  within their limits, and beyond that it breaks them. No such design is looked for. (For a design
  with tails this is the energy of the scaled variables of §3.4.)

**The energy alone.** The working set's energy is a lower bound on the optimum over the cuts
(§2.4). As soon as it passes the most a design can have, there is none. (The bound is used in a
form that rounding cannot spoil: for *any* multipliers $u \ge 0$,
$2\thinspace b\cdot u - \Vert A^\top u\Vert^2$ is at most the optimum's energy.)

**A cut that cannot be brought in.** In case 5 of §2.4, $a_p = A_W^\top r$ with no entry of $r$
positive, and $h$ breaks cut $p$. Any $h'$ that satisfied the working set's cuts would have

$$
a_p\cdot h' = \sum_i r_i\thinspace a_i\cdot h' \le \sum_i r_i b_i = a_p\cdot h \lt b_p ,
$$

so none satisfies cut $p$ as well. In floating point the remainder $e = a_p - A_W^\top r$ is
seldom exactly zero, and the argument proves less: an $h'$ that satisfies them all must have
$e\cdot h' \ge \gamma$, where $\gamma = b_p - \sum_i r_ib_i$, and so an energy of at least
$\gamma^2/\Vert e\Vert^2$. That shows there is none if it exceeds the most a design can have. If
it falls short, nothing is shown, and the outcome is `Numerical`, not `Infeasible` (§2.8).

Either way the statement is about the cuts. Where they include tangents or axes, or discs that
an anchor placed, another anchor would have made other cuts (§1.4), and `designed` tries
others (§2.3).

### 2.6 Check grids

A grid has a *density* $d$, the largest allowed value of $N\Delta\omega$: the number of taps times
the spacing. In a band, the grid is the band's two ends plus the frequencies $\pi i/K$ between them,
where

$$
K = \mathrm{nextpow2}\left\lceil N\pi/d \right\rceil .
$$

Those frequencies are bins of an FFT of length $2K$, so one real FFT of the zero-padded taps (by
the `realfft` crate) gives $H$ at all of them. The grids of the three constraints differ in density,
but $K$ is always a power of two, so every grid's bins are among those of the densest, and one FFT
serves all three. It is used when it is cheaper than summing each point directly, taken as
$\text{points}\times N \gt 8K$. A band too narrow to hold a minimum number of bins gets that many
even steps instead.

* **The first cuts** are evenly spaced and at most $\pi/N$ apart, with at least four steps in a
  band: on the gain floor, and with an anchor, its tangents up to where it goes over (§2.3). That
  is about as close together as the points where a constraint binds in the end, so most of the
  working set is in place from the start.
* **Check grids** have $d = 1$ and at least 10 steps in a band while dragging (*coarse*), and
  $d = 0.25$ and at least 100 steps for final designs (*fine*). The gain floor's is on
  $[0, \omega_c]$, stability's on $[\omega_c, \pi]$ and the ceiling's on both.

With a delay, $N + t_d$ replaces $N$ throughout, and each FFT bin is multiplied by
$e^{-j\omega t_d}$.

**How dense they must be for the response.** A constraint that holds at two neighbouring check
points can still fail between them. Bernstein's inequality bounds by how much. $H$ is a
trigonometric polynomial of degree $N-1$, so

$$
\max|H''| \le (N-1)^2 \max|H| \le N^2\max|H| .
$$

Linear interpolation between two points $\Delta\omega$ apart is off by at most
$\max|H''|\thinspace\Delta\omega^2/8$. So between two check points, $H$ can stray from the line
between its values there by at most

$$
\frac{(N\Delta\omega)^2}{8}\max|H| .
$$

The grids must therefore get denser as $|H|$ grows. The grids of the gain floor and of stability
are each made denser by $\sqrt{\max|H|}$ over their own check points, up to 32 times, which keeps
that bound the same as for $|H| = 1$. $\max|H|$ is measured in every round, and when it calls
for a grid more than 1.5 times denser than it is, the grids are rebuilt before the round's check.
The ceiling's grid is used as it is: on it $|H| \le H_{max}$, and the violation is measured
relative to $H_{max}$. (With a delay, $H_d$ is not a trigonometric polynomial. But Bernstein's
inequality also holds for any bounded sum of complex exponentials with frequencies up to
$N - 1 + t_d$, so $N + t_d$ takes the place of $N$.)

**How dense stability's must be for the region.** The stable region itself changes with
frequency, as fast as the frequency does: the disc and the fillet grow as $\omega^2$. A response
of steady gain crosses the whole fillet while the frequency grows by about $k/2$ of itself. Few
taps at a low frequency cannot change their response that fast, and need not, but a grid spaced
for the taps can step straight over the fillet: 10 taps at $f_c = 0.035$ and $\theta = 6^\circ$
have a grid spacing of 0.008, an eighth of the frequency where the fillet is, and a response that
left the cone's edge too soon broke the margin by 0.003 between two check points that both
passed. So stability's grid also has points spaced by ratio, from $\omega_c$ up to where the FFT
bins are as close: each is $1 + k/8$ times the last, with $k/8$ held between 0.002 and 0.05.

### 2.7 A round's new cuts

Each constraint has a violation, positive where it is broken:

$$
v_g = 1 - \mathrm{Re}\thinspace H_d, \qquad
v_s = k - \mu(H_d/c), \qquad
v_m = \frac{|H|}{H_{max}} - 1 .
$$

Each has the same **limit**, $10^{-5}$. Coarse designs allow ten times as much, which spares them
the last rounds.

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
vertex comes within a margin of the round's threshold (below). The margin is the whole fall from
$y_1$ to the lower neighbour where the peak is then searched for, and a quarter of it where the
parabola is all that is tried.

* **Coarse designs** cut at the vertex if the violation there, evaluated exactly, exceeds the
  threshold, and otherwise at the grid point if it does. An unchecked vertex could make the method
  cycle.
* **Fine designs** search between the neighbours for the true peak by Brent's method: steps to the
  vertex of the parabola through the best three points so far, with golden-section steps where
  those would not do. It stops within $10^{-5}$ of the bracket's width, or after 30 evaluations,
  and cuts there if the violation exceeds the threshold.
* **At a band's end** the maximum has one neighbour and no parabola, and it is searched in the
  same way for coarse designs too. The end point is often one that a cut already holds, with the
  violation's peak a small step inside it: just under $\omega_c$ on the gain floor, for one.

**Which cut.** The cut is made for the response at the peak. A gain floor's needs nothing more. A
ceiling's takes its direction from the response. Stability's depends on the anchor (§2.2): past
where the anchor goes over it is a disc cut in the direction of the response, and up to there it
is the anchor's tangent or the axis, whichever of the two the response breaks by more.

**Leaving small violations for later.** The first rounds break the gain floor and stability by
thousands of limits. Bringing every small violation to its limit at that stage is wasted work,
because the next round moves the response by far more. So each round sets a threshold, a fraction
of the worst violation of those two and never less than the limit itself:

* only their peaks above the threshold get cuts;
* the next solve (§2.4) leaves alone any cut of the gain floor that is broken by less than a
  quarter of the threshold.

As the worst violation falls, so does the threshold, and the last rounds work to the limit
itself: every cut holds to within a quarter of the limit, and every check point to within the
limit. The fraction is 1/20 for a plain design and 1/5 for one with tails, which has few variables,
so that its solves are cheap, and tails that make every look at the response between grid points
dear.

**The other cuts are never left broken.** Every ceiling peak above the limit gets a cut, and
every solve holds the cuts of the ceiling and of the stable region to a quarter of the limit. A
ceiling or disc cut depends on where the response is, so one that is put off has to be made again
later for another direction. And a tangent or axis cut measures a different distance from the
margin that set the threshold: next to a response far below the real axis the margin is short by
its whole gain, while the axis cut is short by its imaginary part alone. Left to the threshold,
such a cut was put off round after round.

**No cut is dropped** within an exchange. A cut that does not bind costs almost nothing: it is
outside the working set, and takes one inner product with the taps in each pass over the cuts
(§2.4). And it earns its keep. Where a constraint binds at an isolated frequency, each round's cut
lands closer to it than the last, and the cuts on either side close in on it round by round.

### 2.8 Stopping and failures

An exchange has a design when a round finds no peak above the limit, and the design is made
again from itself as §2.2 says. Otherwise there are three ways to fail:

* **`Infeasible`**: no design was found. Either the ceiling is below the least gain at $\omega_c$
  (§1.4), or a solve showed that its cuts have no solution (§2.5).
* **`Numerical`**: a solve that makes no headway. It ends at a cut that cannot be brought in
  without showing that none can (§2.5), or it is still bringing cuts in after 20 passes that did
  not raise the energy. Either way rounding has the upper hand, on normals that are all but
  dependent. That happens at the very edge of feasibility, and where the coefficients are huge.
* **`Numerical`** again: the rounds ran out before there was any design, or the grid shows a peak
  that the search between its points cannot find again.

A failure after the first design of an exchange is not a failure of the exchange: the last
design stands. A failure is never a design that breaks its constraints. Whatever `design`
returns has been checked on the grids of §2.6.

Neither kind of failure is a proof that there is no design, except where the cuts are ones that
every design keeps (§2.5): the first design of §2.3 is tried at other sizes, and the design
from other designs, before `design` gives up, and the failure it reports is the last of them.
The GUI treats both alike: it writes "no design found" or "solver failed", and shows the last
design it had, faded.

### 2.9 How good the designs are

The method of §2.2 ends at a design that it can no longer improve by making it again from
itself, and §1.4 says why that is not a proof that nothing can. Nor is a failure a proof that
there is no design (§2.8). This is the evidence. The tests are in `src/design/tests.rs`, and the
studies named below, which take minutes, in `src/design/studies.rs`.

**Against an independent program.** A separate program, sharing no code with this one, solves
each design as a convex problem on a dense grid of frequencies (from 64 to 2048 per tap) for a
fixed $\omega_o$, repeats that with new tangents until the energy stops falling, and does so for
40 values of $\omega_o$ from $\omega_c$ to Nyquist, refining around every local minimum. Ten
specifications, with the disc's radius 1 at the multiple of $f_c$ shown:

| taps | $f_c$ | $\theta$ | disc at | other | its energy, on its finest grid | `design`, final | difference |
|---|---|---|---|---|---|---|---|
| 16 | 0.1 | $30^\circ$ | $3f_c$ | | 6.879208 | 6.879006 | $-0.003\%$ |
| 32 | 0.02 | $20^\circ$ | $5f_c$ | | 3.386397 | 3.386365 | $-0.0009\%$ |
| 32 | 0.05 | $30^\circ$ | $4f_c$ | | 8.311028 | 8.310833 | $-0.002\%$ |
| 32 | 0.05 | $30^\circ$ | $4f_c$ | $H_{max} = 3.636$, which binds | 8.738126 | 8.737813 | $-0.004\%$ |
| 16 | 0.1 | $30^\circ$ | $1.2f_c$ | the corner is on the fillet | 2.138313 | 2.138270 | $-0.002\%$ |
| 16 | 0.1 | $30^\circ$ | $0.8f_c$ | within the disc from $f_c$ | 0.24393 | 0.243927 | $-0.001\%$ |
| 64 | 0.01 | $30^\circ$ | $5f_c$ | $t_d = 1$ | 18.911788 | 18.911075 | $-0.004\%$ |
| 24 | 0.05 | $70^\circ$ | $2f_c$ | | 474.4601 | 474.4327 | $-0.006\%$ |
| 24 | 0.02 | $70^\circ$ | $4f_c$ | | 3779.268 | 3778.539 | $-0.019\%$ |
| 32 | 0.005 | $70^\circ$ | $4f_c$ | $t_d = 1$ | 24718.28 | 24714.48 | $-0.015\%$ |

`design` is the lower every time, by what its limit of violation is worth: its designs may
break each constraint by $10^{-5}$, and that buys more where $\theta$ is large and the gains are
high. With a limit of $10^{-6}$ instead, the differences fall to between $-0.0001\%$ and
$-0.002\%$. Designs made while dragging, at a limit of $10^{-4}$, are lower by up to 0.025% at
$\theta$ of $30^\circ$ and less, and by up to 0.2% at $70^\circ$.

In each of the nine that go over, that program's energy as a function of $\omega_o$ has one
minimum, with a flat bottom: the designs enter the disc above the real axis, and any $\omega_o$
from there to where they cross the axis gives the same design. Their phase is never more than
about $10^\circ$ above $\theta$. For three more specifications it found no design at any
$\omega_o$, and neither does `design` (the test `reports_failures`).

**What must hold whatever the method** (the study `audit`). Some things are true of the designs
of least energy however they are found, and `design` is held to them:

*  A design keeps its constraints at frequencies that no check grid has.
*  A design of $N$ taps is one of more, with zeros after it. So more taps have a design if
   fewer have, with no more energy, and the limit of §3 has one with no more than any of them.
*  A specification that asks for less has a design if this one has, with no more energy: a
   greater $J$, a smaller $\theta$, a higher ceiling. A ceiling above the gain of the design
   without one changes nothing.
*  A design made again from itself, in a new exchange, has no less energy.

For 720 random specifications, designs of 4, 6, 8, 12, 16, 24, 32, 64, 128, 256 and 512 taps
and the limit were made: 3,718 final designs and 383 limits. (400 of the specifications are
drawn as under *Where no design is found* below, and 320 more widely: $f_c$ from 0.0003 to 0.5,
the disc of radius 1 at 0.5 to 30 times $f_c$, a delay of up to 4 samples, and a ceiling for
one in two.)

*  No final design or limit breaks a constraint by more than 1.5 of its limits of violation,
   on the sweep of *How well the constraints hold* below.
*  No design is missing where fewer taps have one, and none has more energy than fewer taps
   have. Every specification with a design has a limit, final and while dragging, with no more
   energy than any of its designs.
*  With a ceiling 1.2 times as high, with a $J$ 1.05, 1.2 and 2 times as great, and with
   $\theta$ 0.95 times as great, no specification is left without a design, or with more energy.
   Under a ceiling 2% above the gain of the design without one, every design has the energy it
   has without, to a part in 1000.
*  Made again from itself in a new exchange, 39 designs, in 18 specifications, have less energy
   by 0.01% or more. Among the first 400 specifications the most is 0.05%. Among the others it
   is 0.19%, but for one specification, at $\theta = 71^\circ$ with a delay of 4 samples, whose
   designs of 24 and 32 taps have 0.5% and 2.5% less. The repeats of §2.2 had stopped at those
   designs, and an exchange begun afresh from them, with other cuts to start from, goes on.
*  Of the same designs made while dragging, 40, in 34 specifications, break a constraint by
   more than 1.5 of their limits, and at most by 4.3.

**Against designs made from other designs** (the study `rivals`). For 300 random specifications
of 8 to 128 taps, 158 of which have a design, the design was made again from each of six others
by §2.2: the designs for a $J$ three times as large and a third, for half of $\theta$, for half a
sample more delay, and for twice and half the taps. Of the 815 that came of it, 10 had less
energy than the design by 0.01% or more, the most by 0.061%. All 10 are at $\theta$ above
$68^\circ$.

**Against going over elsewhere** (the study `passages`). For 200 random specifications of 8 to
64 taps, 105 with a design, the design was held to go over at ten other frequencies, from 0.7 to
1.4 times its own, and made again from itself six times with $\omega_o$ kept there. For four
designs one of those had less energy by 0.01% or more, the most by 0.042%.

**Where no design is found.** Of 1000 random specifications of 8 to 256 taps, 523 have a design
and 477 do not, all of them `Infeasible`. (They are drawn widely: $f_c$ from 0.001 to 0.3,
$\theta$ from $5^\circ$ to $80^\circ$, the disc of radius 1 at 1.1 to 8 times $f_c$, a delay of
up to 2 samples for two in three, and a ceiling for one in three. Without a delay 201 of 326
have a design.) A design that keeps to the cone, with no use of the fillet, until it is within
the disc at a given $\omega_o$, is a point of a convex set, and another program can look for
one: as a linear program on a grid of frequencies, with each disc replaced by a polygon around
it, both of which make one easier to find. For the 307 of the 477 that have at most 64 taps,
132 of them without a ceiling, it found none at any of nine values of $\omega_o$ from
$\omega_c$ to Nyquist: every constraint would have to give by 1.3% or more.

**How well the constraints hold.** Between check points a constraint can be broken by more than
its limit. The worst violation found on a sweep of 100,000 evenly spaced frequencies, up to
40,000 more spaced by a ratio of 1.0004 from $\omega_c/1000$ up, and 40,000 within a tenth of
$\omega_c$, over the designs of random specifications:

| | designs | final | while dragging |
|---|---|---|---|
| plain, 8 to 256 taps | 523 | 1.0 limits | 1.8 of their limits; over 1.5 in one design |
| plain, 8 to 1024 taps | 86 | 1.0 limits | |
| with tails (§3) | 230 | 1.0 limits | 2.7 of their limits; over 1.5 in two designs |

**Time.** One design, in milliseconds on one core, with the disc's radius 1 at $5f_c$ unless
said:

| taps | specification | dragging | final |
|---|---|---|---|
| 16 | $f_c = 0.1$, $\theta = 30^\circ$, the disc at $3f_c$ | 0.3 | 0.7 |
| 64 | $f_c = 0.01$, $\theta = 30^\circ$, $t_d = 1$ | 1.1 | 3.0 |
| 64 | the same, $H_{max} = 8$ | 1.8 | 5.0 |
| 64 | $f_c = 0.02$, $\theta = 30^\circ$, the disc at $3f_c$, $t_d = 2$ | 1.7 | 4.7 |
| 256 | $f_c = 0.01$, $\theta = 30^\circ$ | 3.4 | 8.0 |
| 256 | $f_c = 0.01$, $\theta = 45^\circ$, the disc at $4f_c$, $t_d = 0.5$ | 4.1 | 19 |
| 1024 | $f_c = 0.01$, $\theta = 30^\circ$ | 47 | 93 |
| 1024 | $f_c = 0.02$, $\theta = 45^\circ$ | 180 | 640 |
| 1024 | $f_c = 0.05$, $\theta = 20^\circ$ | 450 | 1130 |

A step of §2.4 costs about the square of the working set's size, so designs that bind at many
frequencies cost the most: long filters whose cone reaches high. Over the 523 random designs of 8
to 256 taps the median is 0.8 ms while dragging and 2.2 ms for a final design, nine in ten
take less than 5 and 15 ms, and the longest 47 and 146 ms. A specification with no design takes
longer to say so, since every way of §2.3 is tried first: 11 ms at the median, 230 ms or less
for nine in ten, and 2.2 s at most. Of 150 random specifications of up to 1024 taps, 86 have a
design, in 8 ms at the median, 110 ms or less for nine in ten and 6 s at most. The other 64
take 31 ms at the median, and up to 4 s.

---

## 3. The infinite-tap limit

As $N \to \infty$ the minimum energy falls to a limit $E_\infty$, reached by an infinite causal
sequence $h_\infty$ with response $H_\infty$. The GUI draws $H_\infty$ as dotted curves: the best
that any number of taps could do.

Plain FIR designs approach the limit slowly. At $f_c = 0.01$, $\theta = 30^\circ$ and a disc of
radius 1 at $5f_c$, where $E_\infty$ is about 4.573, 256 taps give 5.159 and 1024 give 4.712: the
excess falls only as $1/N$. The reason is that $H_\infty$ is *singular* at two frequencies, and
the coefficients of a singular response die away slowly. So the limit is not found by adding
taps. It is found as a few ordinary coefficients followed by **tails**: infinite sequences of fixed
shape, each with one free amplitude.

The rest of this section is about those tails: what they are (§3.1), which ones the limit needs and
why (§3.2 to §3.5), where they are put, how many coefficients go before them and how good the
result is (§3.6), and how they enter the method of §2 (§3.7 and §3.8).

### 3.1 The model

The limit is described by coefficients $c[0], c[1], \dots$ on a basis chosen in §3.4. Until then
they can be read as taps. The model is

$$
c[n] \text{ free for } n \lt N, \qquad
c[n] = \sum_i a_i\thinspace t_i[n] \text{ for } n \ge N,
$$

where each $t_i$ is a tail and $a_i$ is its amplitude. The unknowns are the $N$ coefficients and
the amplitudes: a few dozen numbers in all. The energy is quadratic in them, and every cut is
still linear in them, so the method of §2 applies as it stands.

Every tail has the form

$$
t[n] = q^n\thinspace n^{-s}\cos(n\phi_0 + \varphi),
$$

and there are two kinds:

| kind | shape | what it carries | where it goes |
|---|---|---|---|
| power law ($q = 1$) | $n^{-s}\cos(n\phi_0 + \varphi)$ | a singularity of the response at the frequency $\phi_0$ | $\omega_c$, and where the response leaves the edge of the stable region (§3.3) |
| decaying ($s = 0$) | $(1-\delta)^n\cos(n\phi_0 + \varphi)$ | what the coefficients do before the power laws set in | between two singularities that lie close together (§3.5) |

Each comes in two phases, $\varphi = 0$ and $\varphi = \pi/2$, so that any phase is a combination of
the pair.

The power laws are the exact form of the limit's coefficients far out: for $n$ well beyond
$1/\Delta$, where $\Delta$ is the distance between neighbouring singularities. Two measures bring
that within reach of a few coefficients. A warped frequency axis (§3.4) moves the singularities to
the middle of the axis, however low they are. And where two are still close together, decaying
tails (§3.5) fill in between the coefficients and the power laws.

### 3.2 Why the limit is singular

In the limit the constraints are active on whole intervals: $\mathrm{Re}\thinspace H_d = 1$ up to
$\omega_c$, then the response on the cone's edge, then on the fillet. Because $h_\infty$ is causal,
each term $h[n]e^{-j\omega n}$ stays bounded when $\omega$ is given a negative imaginary part, so
$H_\infty$ is the boundary value of a function analytic in the lower half of the complex
$\omega$-plane. The constraints are boundary conditions on it, of a different kind on each
interval. The function can be singular where the kind of condition changes, and those
singularities set how fast the coefficients decay. Everywhere else it is smooth.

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
(\omega-\omega_0)^m\ln(\omega-\omega_0) \quad\longleftrightarrow\quad h[n] \sim \frac{\cos(n\omega_0+\varphi)}{n^{1+m}} .
$$

The *order* of a tail is its $s$. A singularity of exponent $\beta$ takes tails of orders
$1 + \beta$ and $2 + \beta$, for its first two terms. A logarithm takes orders 1 and 2, and a
logarithm times the distance, orders 2 and 3.

### 3.3 Power-law tails: where the response turns

**At $\omega_c$: from the gain floor's line onto the edge of the stable region.** The limit is at
the least response of §1.2 there. Let $\delta H$ be the change in $H_d$ from that value.

*  On the left, $\mathrm{Re}\thinspace H_d = 1$, so $\delta H$ is purely imaginary:
  $\arg\delta H = \pm\pi/2$.
*  On the right, $H_d$ moves along the edge of $S$. Where the corner is at the angle $\psi$ about
  $+c$ (§2.1), the edge runs at right angles to that: $\arg\delta H = \psi \pm \pi/2$. (The edge
  itself moves with frequency, but smoothly, which does not change the leading term.)

By the argument rule a local solution $\delta H = c\thinspace(\omega-\omega_c)^\beta$ needs
$\pi\beta$ to be $\psi$ up to a multiple of $\pi$:

$$
\beta = \frac{\psi}{\pi} + m, \qquad m = -1, 0, 1, \dots
$$

The term with $m = -1$ is infinite at $\omega_c$, though its energy is finite. In one direction it
only adds energy, and in the other it breaks a constraint, so its amplitude at the optimum is
zero, and the expansion starts at $m = 0$:

$$
H_\infty - H_\infty(\omega_c) \sim |\omega-\omega_c|^{\psi/\pi}, \qquad
h_\infty[n] \sim \frac{\cos(n\omega_c + \varphi)}{n^{1+\psi/\pi}} .
$$

The response is continuous at $\omega_c$ and leaves it as a cusp. On the cone's edge
$\psi = \theta + 90^\circ$ and the exponent is $1/2 + \theta/\pi$: sharpest for small $\theta$, a
square root. On the fillet $\psi$ is larger, and at the fillet's end, where the edge is upright
like the gain floor's line, the exponent reaches 1 and the cusp is gone. (4096 taps at
$f_c = 0.1$ and $\theta = 30^\circ$ leave the corner with an exponent between 0.62 and 0.71,
measured on either side, where this gives 0.667.)

The term after that has the exponent $\psi/\pi + 1$ where both edges are straight. The fillet
is not: moving along its arc by the first term takes the response off the tangent by the square
of that, which makes a term of exponent $2\psi/\pi$, a little before the other. The model has
tails of the orders $1 + \psi/\pi$ and $2 + \psi/\pi$ in either case. With a third, of the order
$1 + 2\psi/\pi$, the energy is lower by 0.01% at most.

**At $\omega_c$, with the disc holding the response 1.** The least response there is 1, which
is within the disc, and from $\omega_c$ on the limit is held by the disc alone, or by the ceiling
if that is lower: a circle of radius $R$ at $\omega_c$, say. Left to itself, the response would
run off along the line $\mathrm{Re}\thinspace H_d = 1$ where the gain floor stops, as a
logarithm: the real and imaginary parts of a causal response are Hilbert transforms of each
other, and a jump in one comes with $\ln|\omega - \omega_c|$ in the other. The circle stops it at
$1 - j\sqrt{R^2 - 1}$. There the response turns off the line onto the circle, which meet at the
angle $\arccos(1/R)$: a junction of exponent

$$
\beta = 1 - \frac{1}{\pi}\arccos\frac{1}{R},
$$

between 1/2 for a large circle and 1 for the smallest. It then runs along the circle, and leaves
it at a door (below). The larger the circle, the shorter the run:

| $R$ at $\omega_c$ | 1.02 | 1.1 | 1.3 | 1.5 | 2 |
|---|---|---|---|---|---|
| the run ends at | $1.29\thinspace\omega_c$ | $1.18\thinspace\omega_c$ | $1.08\thinspace\omega_c$ | $1.04\thinspace\omega_c$ | $1.006\thinspace\omega_c$ |

(plain designs of 512 coefficients at $f_c = 0.01$, without a delay), which is about
$12\thinspace e^{-3.8R}$ of $\omega_c$ beyond it. From $R = 3$ on it is too short to tell from
$\omega_c$, and from any distance the response is the logarithm's.

The model has tails of orders $1 + \beta$ and $2 + \beta$ at $\omega_c$ for the junction, and
of order 2, and one of two things besides:

*  **Where the run is a thousandth of $\omega_c$ or more, the door's own tails,** at
   $\omega_c(1 + 12\thinspace e^{-3.8R})$. That place is a rule of thumb, and need not be
   exact: with the tail of order 2 at $\omega_c$, and the decaying tails that a door so near
   $\omega_c$ brings (§3.5), tails twice as far beyond $\omega_c$ raise the energy by 0.05% at
   most, and half as far by 0.1% at most for $R$ of 1.02 and more, and by 0.4% at $R = 1$.
*  **Where the run is shorter, the logarithm's tail,** of order 1. A disc far above the response
   costs nothing, as it should: the limit is that of the gain floor alone, whose energy has the
   closed form $2f_c/(1 + f_c)$, and the model gives it to six digits.

Never both. A logarithm's response is infinite at $\omega_c$, and the checks stop a hair short
of it (§3.8). With the circle far off that does no harm: at the hair the response is nowhere
near it. But where the line all but touches the circle, a model that has the run would use a
logarithm for something else: a jump at $\omega_c$, from the line to a point well along the
circle, that breaks both constraints inside the hair and nowhere outside it. No filter makes
such a jump, and plain designs do not approach it however long they are. At $R = 1$ and
$f_c = 0.1$ that model has 14% less energy than designs of 256 to 4096 taps approach, and at
$R = 1.002$ 8% less; without the logarithm it has what they approach, to 0.1%. From $R = 1.04$
on a logarithm beside the run would be left with an amplitude of a millionth.

**The door: where the response leaves the edge of the stable region.** Past $\omega_c$ the
limit follows the edge of the stable region: the cone's edge, then the lower fillet, and if it
comes to the fillet's end, the disc's circle, which the fillet's arc runs into without a corner
(the two circles touch at the real point $(1-k)c$). Somewhere on the fillet or on the disc's
circle it leaves the edge for the inside, and nothing holds it from there on. Call that
frequency the *door*, $\omega_0$.

What makes the response singular there is how the edge lets go of it. The optimum is a
combination of the normals of the cuts that bind, with their multipliers as weights (§2.4). In
the limit the cuts bind at every frequency up to the door, and the multipliers become a density
$\lambda(\nu) \ge 0$. A cut at the frequency $\nu$ whose half-plane has the inward normal
$n(\nu)$ contributes a response that is $n(\nu)/2j(\omega-\nu)$ near its own frequency, so near
the door

$$
H_\infty(\omega) = \frac{1}{2j}\int^{\omega_0}\frac{\lambda(\nu)\thinspace n(\nu)}{\omega-\nu}\thinspace d\nu
+ \text{a smooth function} .
$$

*  If the density ended at the door with a value other than zero, the integral would have a
   logarithm there, as the gain floor's has at $\omega_c$ when it stops while it still binds.
   At the door it cannot. A logarithm is $j\pi$ less on the left than on the right, so that
   past the door the response would stand off from where the edge held it, by $\pi/2$ times
   the density, to the side that is not stable.
*  So the density falls to zero at the door, in proportion to the distance from it, and the
   integral's singular term is
   $C\thinspace(\omega-\omega_0)\ln(\omega-\omega_0)$, with $C$ along the edge.

The response is continuous at the door. Along the edge its speed grows as the logarithm of the
distance, on both sides. Across the edge there is a kink: by the argument rule the logarithm has
$j\pi$ less on the left, which there cancels the response's motion across the edge and on the
right does not. So the gain, or the phase, turns a corner at the door when it is plotted against
frequency, though in the plane of $H$ the response comes away along the edge. Its coefficients
decay as $n^{-2}$, and the tails at the door have the orders 2 and 3.

Plain designs of many taps show all of it. At $f_c = 0.01$, $\theta = 30^\circ$, a disc of radius
1 at $5f_c$ and a delay of 1 sample, 4096 taps hold the gain within $10^{-5}$ of the disc's radius
from $13.4f_c$ to $14.7f_c$, while the phase falls from 0 to $-17^\circ$, ever faster. Then the
gain turns down at a corner. Without the delay the same happens between $12.1f_c$ and
$12.4f_c$, and with a delay of 2 samples between $14.3f_c$ and $18.4f_c$. A design can also leave
sooner, from the fillet: at $f_c = 0.1$ with the disc of radius 1 at $3f_c$, 2048 taps leave it
where the phase is still $7^\circ$, and are inside the disc a little later.

The door is not where the specification says. The design chooses it. §3.6 says how the tails are
put there.

**What has no tail.** The response also turns where it leaves the cone's edge for the fillet, and
where it passes from the fillet's arc onto the disc's circle. At both the edge has no corner, only
a change of curvature, and what is left is too weak to matter: a logarithm times the square of the
distance. Under a ceiling the response follows the fillet until its gain is the ceiling's, turns
there onto the ceiling's circle, and runs along that, coming within the disc on the way, until it
leaves it: at $f_c = 0.01$, $\theta = 30^\circ$, a disc of radius 1 at $5f_c$ and $H_{max} = 4$,
2048 taps are on the fillet from $6.4f_c$ to $9.5f_c$ and on the ceiling from there to $21f_c$.
The turn onto the ceiling is a corner between two edges, and the place where the response leaves
the ceiling is a door like the other. Neither has tails. They are left to the coefficients, and
are what a ceiling needs more of them for (§3.6).

**The orders, in sum:**

| where | singularity | orders $s$ of its tails |
|---|---|---|
| $\omega_c$, the corner on the edge of the stable region at the angle $\psi$ | cusp of exponent $\psi/\pi$ | $1 + \psi/\pi$, $2 + \psi/\pi$ |
| $\omega_c$, the disc holding the response 1 | junction of exponent $\beta$ | $1 + \beta$, 2, $2 + \beta$ |
| the same, where the run along the circle is too short for a door | from afar, a logarithm | 1 as well |
| the door | logarithm times the distance | 2, 3 |

The exponents $\psi/\pi$ and $\beta$ are taken to the nearest 1/1024 (§4.1).

**A delay** changes none of this. The conditions hold for $H_d$, and $H = e^{j\omega t_d}H_d$
differs from it by a factor that is smooth. So $H$ has singularities of the same orders at the
same places, and each one's second tail takes up the factor's slope.

### 3.4 The warped axis

The power laws are exact only far out, at $n$ well beyond $1/\Delta$, where $\Delta$ is the distance
between neighbouring singularities: $\omega_c$, the door, and their mirror images at negative
frequencies. At low frequency $\Delta$ is small, and ordinary taps would be needed out to several
times $1/\omega_c$ before the tails could take over.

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
their squares, and each cut is still linear in them, with $A(\phi)e^{-jk\phi}$ in place of
$e^{-j\omega n}$. Everything in §2 applies on the $\phi$ axis, with $A$ as one more factor beside
the delay's. The singularities keep their kinds and orders too: the warp is a smooth change of
variable, and $A$ is smooth and never zero, so $C$ is singular at the warped frequencies exactly as
$H$ is at the true ones. The model of §3.1 is therefore a model of $c[k]$ in $k$, with its tails at
the warped $\omega_c$ and door.

`design` takes

$$
r = \max\left(1, \frac{1}{\sqrt{\tan(\omega_c/2)\tan(\omega_x/2)}}\right),
$$

with $\omega_x$ the door, or before that is known, the guess of §1.2. That puts the two
symmetrically about $\phi = \pi/2$, as far from each other and from their mirror images as they
can be, and never squeezes the low frequencies. With $r = 1$ the basis is the ordinary taps.

Three details:

*  **Scaling.** At low frequencies $|A|$ is about $\sqrt r$ where the constraints bind, and the
  energy is of order $1/r$, which can be far below the absolute tolerances of §2.4. So the design
  is made with $A/\sqrt r$, whose coefficients are $\sqrt r$ times the true ones, and its solution
  is scaled back.
*  **Grids.** $A\thinspace C$ is a trigonometric polynomial of degree $N$ in $\phi$, so $N + 1$
  replaces $N$ in the grid spacing (§2.6). The delay's factor $e^{-j\omega t_d}$ is not smooth in
  $\phi$: towards $\phi = \pi$ the true frequency moves $r$ times faster than $\phi$. So the delay
  does not enter the spacing. Each band gets extra points instead, evenly spaced in $\omega$ with
  $t_d\Delta\omega$ at most the grid's density. Stability's points spaced by ratio (§2.6) are
  spaced in the true frequency, and run the whole way up.
*  **Low frequencies.** Scaling every frequency down by a factor scales $r$ up by it and leaves
  the warped problem unchanged, except for the delay, which matters less and less. So the limit
  costs the same to compute at $f_c = 10^{-8}$ as at $10^{-2}$, and its energy scales with the
  frequency.

### 3.5 Decaying tails: close pairs of singularities

The warp centres $\omega_c$ and the door, but it cannot keep every singularity away from every
other. Each is a singularity of $C$, and so is its mirror image at $-\phi$, since the response at
negative frequencies is the conjugate. Three pairs can end up close together:

| pair | its midpoint | close when |
|---|---|---|
| $\omega_c$ and its mirror image | $\phi = 0$ | the door is far above $\omega_c$ |
| the door and its mirror image | $\phi = \pi$ | the door is far above $\omega_c$ |
| $\omega_c$ and the door | midway between them | the door is just above $\omega_c$ |

On the warped axis, a door at $\rho$ times $\omega_c$ puts both about $2/\sqrt\rho$ from the ends
of the axis when $\rho$ is large, and about $\ln\rho$ apart when it is near 1.

Out to $n \approx 1/\Delta$ the power laws do not yet hold, and the coefficients follow some other
course:

*  **A door far above $\omega_c$.** Between the two the response has the constant phase $\theta$
  for most of the way, so it is close to a fractional power, a constant times
  $(j\tan(\phi/2))^{2\theta/\pi}$, which is singular at both ends of the axis. Its coefficients go
  as powers of $n$ set by $\theta$, until $n$ is large enough to tell a singularity and its mirror
  image apart.
*  **A door just above $\omega_c$.** From a distance the two are one feature of width $\Delta$.
  Its coefficients oscillate at its frequency with an amplitude that changes slowly, until $n$ is
  large enough to tell the two apart.

Ordinary coefficients would have to run out past $1/\Delta$. Instead, each close pair gets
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

A pair further apart than about $32/N$ gets none, so an ordinary design has few of these tails or
none at all.

**Why exponentials.** There are two ways to see it. In $n$: a sum of exponentials whose rates are
in a fixed ratio follows any power of $n$ closely over the range the rates span, because $n^{-p}$ is
an integral of $e^{-nt}$ over $t$ with the weight $t^{p-1}$, and the sum is that integral taken in
equal steps of $\ln t$. In frequency: each tail is a pole just inside the unit circle, at the
distance $\delta$ behind the midpoint, and a row of poles closing in on a point by a fixed ratio is
the standard way to approximate a function that is singular there. (Fractional-order filters are
built from such rows.)

### 3.6 Finding the door, and how many coefficients

**Finding the door.** The tails of §3.3 have to be at the door, and the door is where the design
puts it. Tails in the wrong place are a poor model: the response can then leave the edge at a
corner only where they are. So a limit whose corner is on the edge of the stable region is made
in three steps:

1. **A first limit** without tails at the door, from nothing and to the coarse tolerances. Its
   coefficients have to do the corner's work, and do it poorly, but it goes over somewhere
   (§2.2). The door is near there: at 0.8 to 2 times that frequency for the specifications of
   this section, and the further above it the longer the delay.
2. **Trials.** A trial is a limit with tails at a candidate door, made from the first limit by
   §2.2 and held to what a dragged one is. Each keeps the constraints, so of two doors the
   better is the one whose trial has less energy. `least` looks for the least in
   $x = \ln(\omega_0/\omega_o)$:
   *  It tries $x = 0$ and $x = 0.1$, and then beyond whichever end is the better, twice as far
      again each time, until the best trial has a worse one on either side.
   *  It then tries where the parabola through those three turns: once, if the three are less
      than 0.4 apart, and otherwise again and again until the parabola turns within 0.02 of the
      best trial.
   *  A trial with no design counts as infinite, and the next is halfway to it.

   The trial of least energy is the limit while dragging: of four trials for nine limits in
   ten, and of eight at most.
3. **A final limit** is made from that trial, with tails where it has them, to the fine
   tolerances.

The energy is stationary in the door's place at the best one, so a door that is a little out
costs little energy: at $f_c = 0.01$, $\theta = 30^\circ$ and a delay of 1 sample, tails 5%
either way of the best place raise it by 0.04% to 0.08%. It shows in the curves, though, as a
corner in the wrong place.

What the tails at the door gain, as the energy's excess over what 128 coefficients give, for
final limits with the GUI's coefficients (the study `doors`):

| specification (the disc of radius 1 at $5f_c$, or at $3f_c$ for $f_c = 0.1$) | without | with |
|---|---|---|
| $f_c = 0.01$, $\theta = 30^\circ$ | 4.6% | 0.11% |
| the same, $t_d = 1$ | 2.5% | 0.05% |
| $f_c = 0.1$, $\theta = 30^\circ$ | 0.4% | 0.04% |
| $f_c = 0.01$, $\theta = 60^\circ$ | 4.9% | 0.02% |
| $f_c = 0.02$, $\theta = 10^\circ$, $t_d = 0.5$ | 1.2% | 0.08% |

Where the disc holds the response 1 at $\omega_c$ the door's tails are where §3.3 puts them,
in the first limit already, and there are no trials.

**How many coefficients.** `limit_taps` gives

| design | $N$ |
|---|---|
| while dragging | 12 |
| final | 24 |
| final, under a ceiling | 32 |

and half as many again for each sample of delay or part of one, up to four. A ceiling gets more
because of the turns that have no tail (§3.3). A delay gets more because its lag turns the
response faster the higher the frequency, between the two singularities and above them, which
the coefficients have to follow: at $f_c = 0.01$, $\theta = 30^\circ$ and a delay of 2 samples,
24 coefficients leave the energy 0.2% high and 48 leave it 0.07% high.

If the first limit has no design, or no trial has one with less energy than it, or the final
limit fails, the steps are done again with twice as many coefficients, and then with four
times, but with no more than 96. That is what a door far above $\omega_c$ takes: at
$f_c = 10^{-4}$ with the disc's radius 1 at $30f_c$, 24 coefficients have a limit while
dragging and no final one, and 48 have both. If that fails too, the limit makes do without tails
at the door: it is the first limit, of the most coefficients that have one, made again to a
final design's tolerances if it is to be final. (None of the 230 random limits below comes to
that.) And if nothing comes of that either, the limit is made from the limit without the
ceiling (§2.3).

**Accuracy.** The energy's excess over what 128 coefficients give, for ten specifications
(the test `limit_matches_references`: discs at 0.8 to 30 times $f_c$, $f_c$ from $10^{-6}$ to
0.1, $\theta$ of $30^\circ$ to $60^\circ$, delays up to 2, one ceiling), is 0.14% at most for
final limits and 0.75% at most while dragging. Of the first 400 random specifications of §2.9,
230 have a limit with the GUI's coefficients, and 219 of those have one with 128:

| | dragging | final |
|---|---|---|
| half within | 0.10% | 0.03% |
| nine in ten within | 0.34% | 0.12% |
| worst | 4.8% | 0.7% |

(128 coefficients are not always the better: in a few cases the GUI's are, by up to 0.014%.) The
worst are under a ceiling. Every limit is itself a filter that keeps the constraints (but for
the hair at a logarithm, §3.8), so its energy errs on the high side: the dotted curve is a
response that can be reached, a little above the least.

**Against long designs** (the study `approach`). 128 coefficients are more of the same model,
and cannot show what the model itself has wrong. Long plain designs can, where the band is wide
enough for them to come near the limit. For 400 random specifications with $f_c$ from 0.05 to
0.3, designs of 256, 512 and 1024 taps were made. Where their energies fall as a power of the
number of taps, the value at which that power law ends is what the limit should have. Half of
the specifications have the disc's radius 1 within a ten-thousandth to a tenth of $f_c$ itself,
on either side, and a third have a ceiling, half of those within as little of the least gain at
$f_c$: there the response's course changes kind, and a model has the most to get wrong.

268 of the specifications have a design of 1024 taps. Every one has a limit, final and while
dragging, and 258 have such an end.

*  The final limit is 0.03% above it at the median, and between 0.15% below and 0.32% above for
   nine in ten. At the extremes it is 0.64% above, and 1.4% below, which is what its limit of
   violation is worth there (§3.8).
*  The limit made while dragging is 0.04% above it at the median, and between 1.3% below and
   0.29% above for nine in ten. The ten furthest below, by 2% to 31%, are all next to the
   touching disc at $\theta$ above $50^\circ$ (§3.8).
*  The final limit has more energy than 1024 taps in two cases, by 0.09% and 0.02%, both under
   a ceiling within 0.2% of the gain floor's line. While dragging it has in nine, by 0.5% at
   most.
*  No final limit breaks a constraint by more than 1.5 of its limits of violation. Two made
   while dragging do, by 4 and by 9: under a ceiling over a close pair of singularities, and
   on a run along the disc's circle, where the phase turns fast between check points.

**Time.** One limit, in milliseconds on one core, at $\theta = 30^\circ$ with the disc's radius 1
at $5f_c$ unless said:

| specification | dragging | final |
|---|---|---|
| $f_c = 0.01$ | 21 | 30 |
| the same, $t_d = 1$ | 18 | 38 |
| the same, $t_d = 1$ and $H_{max} = 8$ | 23 | 73 |
| the same, $t_d = 2$ | 47 | 94 |
| $f_c = 10^{-6}$ | 23 | 35 |
| $f_c = 10^{-4}$, the disc at $30f_c$ | 37 | 184 |
| $f_c = 0.1$, the disc at $0.8f_c$ | 4 | 16 |
| $f_c = 0.1$, the disc at $f_c$ | 3 | 15 |

Over the 230 random limits the median is 22 ms while dragging and 47 ms for a final limit, nine
in ten take less than 40 and 120 ms, and the longest 0.9 and 1.1 s. Finding that there is none
takes longer, since every size is tried: 103 and 173 ms at the median, and up to 1.0 s.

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

**Energy.** $E = \sum_{n \lt N} c[n]^2 + \sum_{i,j} a_ia_j\langle t_i, t_j\rangle$, where the
tails' inner products $\langle t_i, t_j\rangle$ make up their Gram matrix. By the product formula
for cosines, with $q = q_iq_j$ and $s = s_i + s_j$,

$$
\langle t_i, t_j\rangle = \sum_{n\ge N} t_i[n]\thinspace t_j[n] = \tfrac12\mathrm{Re}\left[e^{j(\varphi_i-\varphi_j)}\thinspace T_s(N, q, \phi_i-\phi_j) + e^{j(\varphi_i+\varphi_j)}\thinspace T_s(N, q, \phi_i+\phi_j)\right] .
$$

**Whitening.** Factor the Gram matrix as $LL^\top$ (Cholesky) and let $u = L^\top a$. Then the
tails' energy is $\Vert u\Vert^2$, so in the variables $(c[0], \dots, c[N-1], u)$ the energy is a
plain sum of squares again, which is what §2.4 minimizes. A cut's coefficients on the tails become
$L^{-1}$ times what they were. These normals are not sampled sinusoids, so their inner products
have no closed form. With so few variables that does not matter, and the working set is kept in
its second form (§2.4).

**Dropping.** The power laws are factored first, in order of $s$, and then the decaying tails, and
a tail that is numerically a combination of those before it is dropped. That is decided by what is
left of its diagonal entry after the earlier tails are projected out. A tail is kept if the
remainder is above $10^{-8}$ of the entry, so that the tail is at least $10^{-4}$ radians from the
span of the others, and above $10^{-13}$, which is clear of the rounding in $T_s$ (§4.1). Decaying
tails with neighbouring rates are close to each other, so a few of them usually go.

### 3.8 Safeguards for tails

**Only the orders that occur.** A power law of an order the optimum does not have is not harmless.
One that is singular enough can break a constraint closer to its frequency than any check point,
and gain energy by it. The $m = -1$ term of §3.3 is one example: offered to the solver, it would
be taken up with the sign that breaks stability closer to $\omega_c$ than the nearest check
point. The logarithm beside a run along the disc's circle is another (§3.3). Decaying tails
carry no such risk: their responses are smooth.

**Grids for tails.** A design with tails starts from a grid of density 2 on the gain floor
(§2.6), with the last two of the additions below, and the exchange fills in where needed. Its
check grids have all three.

*  **At $\omega_c$ and at the door**, where the power laws are singular, points crowd both sides:
  at distances that shrink by a fixed ratio, from the width of the band between two such
  frequencies (or an end of the axis) down to $10^{-8}$ of it. The ratio is 1 plus the grid's
  density, and between 1.25, as for a final design, and 2. Near a singularity the response varies
  with the logarithm of the distance, and a peak of the violation can hide between points that are
  far apart on that scale. The grids of stability and of the ceiling are split at the door for
  this, and the ceiling's at $\omega_c$. The two ends of the axis have no power law, and no such
  points.
*  **At a logarithm**, no point comes within a hair of the singularity: $2\times10^{-10}$ of its
  distance from the nearer end of the warped axis, which is about that fraction of its true
  frequency. Points that would are moved out to that distance. Within the hair the model's
  response exceeds the disc, and any ceiling, and no filter follows it there: a filter's
  response runs along the circle for a stretch too short to model, and is the logarithm's
  from any distance (§3.3). Only a model without a door has a logarithm, which is one whose
  circle has a radius above 2.47 at $\omega_c$. For the 20 such specifications of §3.6's study
  `approach` the final limit is between 0.09% below what long designs approach and 0.39% above.
*  **Around a close pair** (§3.5), the tails' responses vary with the distance $d$ from the pair's
  midpoint, in proportion to $d$. So on either side of the midpoint there are points at distances
  that grow by the ratio $1 + \text{density}/2$, from a quarter of half the pair's separation (or
  $10^{-9}$ if that is more) out to $2/(N+1)$, where the ordinary grid is as dense. That
  quarter is the slowest decaying tail's rate, and the width of its response's peak at the
  midpoint, so within it there are points as close together as the first of those steps.
  Without them a limit made while dragging can pass a ceiling by ten of its limits of
  violation between the midpoint and the first point.

**Nearly dependent normals.** Where the door is far above $\omega_c$ the response grows as a
power of frequency across the cone, and the coefficients must cancel almost completely to hold
the gain floor at the low end. That makes the working set's normals very nearly dependent, which
is what the second form of the working set is for (§2.4).

**Where the line all but touches the disc.** With the disc's radius at $\omega_c$ just below 1
the corner is at the fillet's very end, a little above the real axis. Just above 1 the response
turns onto the circle a little below it. The limit's energy is continuous through radius 1 and
has a cusp there, rising as the square root of the distance on either side: at $f_c = 0.01$ and
$\theta = 30^\circ$ it is 0.0469, 0.0527, 0.0551 and 0.0600 with the radius 1 at 0.999, 1,
1.0001 and 1.001 times $f_c$. Two things follow.

*  **A limit of violation is worth more energy there than anywhere else,** and the more the
   larger $\theta$ is: it is a limit on the margin, and the disc's radius is only $1-k$ of $c$.
   At $\theta = 73^\circ$ with the radius 1.0004, the final limit has 1.4% less energy than
   long designs approach (§3.6); with a limit of violation of $10^{-6}$ in place of $10^{-5}$ it
   has what they approach, to 0.005%. While dragging, with $10^{-4}$, a limit can take the
   response 1 for held by the disc where it is not quite: at $\theta$ above $50^\circ$ and a
   radius within 0.1% of 1 it then has from 2% to 31% less energy than long designs approach.
   Plain designs made while dragging do not. They are made from a first design that goes
   round the corner, and in the two worst of those cases have 0.1% and 0.6% less energy than
   the final ones.
*  **A response must not be taken to go over at $\omega_c$,** which is what the rule of §2.2
   for a radius just below 1 is for. Of the specifications of §3.6's study `approach`, 49
   have the radius within a thousandth of 1 and a design of 1024 taps, and every one has a
   limit.

**Where the limit fails,** the GUI draws none. A finite design can exist where the limit's few
variables find none, though neither study has a case of it: all 380 specifications of §2.9's
audit with a design have a limit, and so have all 268 of §3.6's with a design of 1024 taps.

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
  as fast as $(2\pi)^{-k}$, so the terms fall as $(|\mu|/2\pi)^k$. The code sums those that are
  above $10^{-17}$ of the first, $40/\ln(2\pi/|\mu|)$ of them. With $|x| \le \pi$ and
  $q \ge 1/2$, $|\mu|$ is at most 3.3, where that is 60, and it is 22 at $|\mu| = 1$.
* **Precomputation.** The coefficients and $\Gamma(1-s)$ depend only on $s$, so they are computed
  once per tail order, the gamma function by `libm::tgamma`. The series is then summed by Horner's
  rule.
* **Cancellation.** A tail sum far out is a small number, found by subtracting the head from the
  polylogarithm. The usual route to the polylogarithm, through Jonquière's inversion formula and
  Hurwitz zeta values, cancels heavily and loses that small number's accuracy. The expansion above
  does not cancel, so the polylogarithm is good to about $10^{-16}$. The subtraction still leaves
  that as an absolute error in a sum of size $N^{1-s}$. For the Gram matrix's largest order,
  $s_i + s_j = 6$, that is 2 parts in $10^8$ at $N = 32$ but 5 in $10^4$ at $N = 256$, which is
  why tails that the matrix cannot tell apart are dropped (§3.7).
* **Orders near a whole number.** Close to a whole number $m$, the singular term and the term
  $k = m - 1$ of the sum are each about $1/(s - m)$, and cancel. So $s$ is kept away from
  there: the exponents of §3.3 are taken to the nearest 1/1024, which makes every order, and
  every sum of two, either a whole number, with its own form above, or at least 1/1024 from
  one, where the two terms lose three digits and no more. Left as they come, the orders where
  the disc holds the response 1 at $\omega_c$ close in on whole numbers as the disc grows
  ($2 + 2\beta$ is 3 plus $2/\pi R$), and the limit for the gain floor alone would be the first
  to lose its accuracy.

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
