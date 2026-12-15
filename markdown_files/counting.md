# Counting Methods for Statistical Mechanics
## Introduction
Many counting problems in statistical mechanics become difficult not because the arithmetic is difficult, but 
because several different questions must be answered before selecting the correct counting formula.

Terms such as

balls and boxes,
stars and bars,
distinguishable and indistinguishable objects,
permutations,
combinations,
and multinomial coefficients

describe related but different counting situations.

A reliable approach is therefore:

Do not begin by looking for a formula. First determine exactly what is being counted.

Once the nature of the objects, containers, and restrictions has been identified, the appropriate counting method 
 usually becomes much clearer.

## A Systematic Counting Procedure
Before applying any counting formula, answer the following questions.

Step 1: What exactly am I counting?
Examples include:

all possible microstates,
the microstates belonging to one particular macrostate,
selections of objects,
arrangements of objects,
or ordered sequences.
This question should come first because different counting problems involving the same physical system can 
 require completely different formulas.

Step 2: Are the objects distinguishable?
Ask whether exchanging two objects creates a new state.

If exchanging two objects produces something physically or mathematically different, the objects are distinguishable.

If exchanging them produces exactly the same state, they are indistinguishable.

For the QB state-counting problem considered here, the energy quanta are treated as indistinguishable.

Step 3: Are the boxes or sites distinguishable?
Ask whether exchanging the identities of two containers creates a different state.

For QB, the lattice sites are labeled and therefore distinguishable.

For example,

(2, 1, 0, 0)
and

(1, 2, 0, 0)
are different microstates.

The occupation numbers are the same collection of numbers, but they are attached to different lattice sites.

Step 4: What occupancy restrictions apply?
Determine whether:

an empty box is allowed,
multiple objects can occupy a box,
exactly one object is allowed per box,
there is a maximum occupation,
or occupation is otherwise unrestricted.

For the present QB model:

empty lattice sites are allowed,
multiple quanta may occupy the same site,
and the only overall restriction is conservation of the total number of quanta.

Step 5: Does order matter?
This question often determines whether permutations or combinations are appropriate.

Do not decide this based merely on how the problem is written.

Instead ask:

Would changing the order or assignment create a genuinely different state?

  ### Recognizing Ordinary Combinations Versus Stars and Bars

  The wording of a physical problem may hide its counting structure. Words such as *choose*, *assign*, and
  *distribute* are clues, but they do not determine the formula. First define what constitutes one distinct
  outcome and what restrictions apply. Then ask whether each outcome can be represented uniquely by a selection
  or by a list of nonnegative occupation numbers.

  **Ordinary combinations: selecting which distinguishable objects have a property**

  Suppose N distinguishable coins occupy labeled positions. Each shows exactly one state: heads or tails.
  How many configurations have exactly n heads? A configuration is uniquely specified by choosing **which n
  positions** show heads. All other positions must show tails:

  `C(N, n) = N! / [n! (N - n)!]`

  For four labeled positions and two heads, the six choices of head positions are AB, AC, AD, BC, BD, and CD.
  The coins need not be physically selected. The *one-to-one correspondence* between configurations and subsets
  is what justifies the formula.

  The same reasoning applies to a two-state paramagnet with N distinguishable atomic sites. If n dipoles point
  up and N - n point down, choosing which n sites are up completely fixes the configuration:

  `Omega(N, n) = C(N, n)`

  **Heads and tails, like up and down, are alternative states of each object, not independent items that can
  be piled onto a site.** Each site has exactly one state. One may loosely say that state labels are
  "distributed" among sites, but that is a constrained *assignment* problem, not Stars and Bars.

  **Stars and Bars: allocating identical countable units to distinguishable recipients**

  Suppose Q indistinguishable energy quanta are allocated among M labeled lattice sites. Each site can receive
  zero, one, or several quanta, and all Q quanta must be accounted for. A microstate is the ordered occupation
  list `(q_1, q_2, ..., q_M)` satisfying

  `q_1 + q_2 + ... + q_M = Q`, with every `q_i >= 0`.

  The number of such lists is

  `Omega(Q, M) = C(Q + M - 1, M - 1) = C(Q + M - 1, Q)`.

  For Q = 3 and M = 4, there are `C(6, 3) = 20` occupation lists. Here the quanta are allocatable units,
  and multiple units can occupy one site. That is the structural feature absent from the coin and paramagnet
  examples.

  **A practical recognition test**

  1. **Define one outcome.** Is it a set of labeled objects in a specified state, or a list of amounts at
     labeled sites?
  2. **Identify what is being counted.** Are heads/up orientations properties of coins/atoms, or are quanta
     independently allocatable countable units?
  3. **Check occupancy restrictions.** Does each labeled object have exactly one of two mutually exclusive
     states? Or can a recipient hold any nonnegative number of identical units?
  4. **Find a one-to-one representation.** If choosing n of N labeled objects fixes the entire outcome, use
     `C(N, n)`. If every outcome corresponds to a nonnegative integer solution of a fixed-sum equation,
     use Stars and Bars when there are no additional upper bounds.
  5. **Only then select the formula.** A problem described as a "distribution" is not automatically a
     Stars and Bars problem.

  | Question | Ordinary combination | Stars and Bars |
  | --- | --- | --- |
  | What uniquely specifies an outcome? | Which n of N labeled objects have a property | How Q identical units are allocated to M labeled sites |
  | Can one site receive multiple counted units? | Not applicable: each object has one state | Yes, with no upper bound |
  | Typical model | Exactly n heads or up dipoles | Q quanta among M sites |
  | Count | `C(N, n)` | `C(Q + M - 1, M - 1)` |

  **Important qualification:** A binomial coefficient also appears in the Stars and Bars formula. The
  distinction is not the notation `C(a, b)` but *what is being chosen*: in ordinary combinations, a subset
  of labeled objects; in Stars and Bars, the separator positions in an encoding of an allocation. More
  complicated state-assignment problems can require multinomial coefficients, as discussed in Appendix A.

## The Current QB Example
Consider the finite system

Q = 3 quanta
M = 4 lattice sites
The quanta are indistinguishable.

The lattice sites are distinguishable.

A site may contain zero or more quanta.

The total number of quanta is conserved.

Therefore, every microstate satisfies

n_1 + n_2 + n_3 + n_4 = 3
with

n_i >= 0
Two important but different counting questions can now be asked.

## Problem A: How Many Total Microstates Exist?
We want to count all nonnegative integer solutions of

n_1 + n_2 + ... + n_M = Q
This is a stars-and-bars problem.

The number of accessible microstates is

Omega(Q,M) = C(Q + M - 1, Q)
or, equivalently,

Omega(Q,M) = C(Q + M - 1, M - 1)
where C(a,b) denotes a binomial coefficient.

For

Q = 3
M = 4
we obtain

Omega = C(3 + 4 - 1, 3)

      = C(6,3)

      = 20

Therefore, the system has exactly

Omega = 20
accessible microstates.

This agrees with direct hand enumeration.

## Mental Trigger for Stars and Bars
When the problem says, in effect,

Distribute Q indistinguishable objects among M distinguishable boxes, allowing zero or more objects in each box,

think:

Stars and bars.

For the QB problem:

stars represent quanta,
boxes represent labeled lattice sites,
and bars separate the occupations of neighboring boxes in the counting representation.

## Problem B: How Many Microstates Belong to One Specified Macrostate?
Now suppose the occupation macrostate is already known.

An occupation macrostate is identified here by its **Lattice Site Quanta Occupation Histogram 
(LSQOH, or OH for short)**. The OH records how many sites have each occupation number, without retaining 
which labeled sites have those occupations.

Write the OH as

`OH = (N_0, N_1, ..., N_Q)`

where

N_0 = number of sites containing 0 quanta
N_1 = number of sites containing 1 quantum
N_2 = number of sites containing 2 quanta
...
Consider the macrostate

(N_0, N_1, N_2, N_3) = (2, 1, 1, 0)
This says:

2 sites contain 0 quanta,
1 site contains 1 quantum,
1 site contains 2 quanta,
0 sites contain 3 quanta.
Now the question has changed.

We are no longer asking:

How can three quanta be distributed among four sites?

Instead, we are asking:

Given this occupation histogram, how many ways can these occupations be assigned to the four 
distinguishable lattice sites?

This is a multinomial counting problem.
See Appendix A.

The multiplicity of the macrostate is

W = M! / (N_0! N_1! ... N_Q!)
For

(2, 1, 1, 0)
we obtain

W = 4! / (2! 1! 1! 0!)

  = 24 / 2

  = 12
Therefore this occupation macrostate contains 12 distinct microstates.

This again agrees with direct hand enumeration.

## Why the OH identifies a macrostate: M = 7, Q = 7

A **microstate** is the complete ordered list of quanta at the seven labeled sites. A **macrostate**, for the 
occupation-statistics description chosen in this study, is the collection of all microstates having the same OH. 
Thus, the OH is the identifying signature connecting the microstate description to the macrostate description: 
it preserves occupation frequencies and discards site labels.

Consider two microstates, each with seven sites and seven quanta:

- `A = (0, 0, 1, 1, 1, 2, 2)`
- `B = (0, 1, 1, 1, 1, 1, 2)`

Both use the occupation values 0, 1, and 2, but **their frequencies differ**:

| Microstate | Sites with 0 | Sites with 1 | Sites with 2 | OH |
|---|---:|---:|---:|---|
| A | 2 | 3 | 2 | `(2, 3, 2, 0, 0, 0, 0, 0)` |
| B | 1 | 5 | 1 | `(1, 5, 1, 0, 0, 0, 0, 0)` |

Both OHs satisfy the constraints:

```text
sum(N_n) = M = 7
sum(n * N_n) = Q = 7
```

Why different Macrostates?
Yet A and B belong to **different macrostates** because their OHs differ. Any rearrangement of A's occupations among 
the seven labeled sites belongs to A's macrostate, and similarly for B.

Their respective multiplicities are:

```text
W_A = 7! / (2! * 3! * 2!) = 210
W_B = 7! / (1! * 5! * 1!) = 42
```

This illustrates the key conceptual order: **define the equivalence of microstates by their OH first; then count the 
microstates in each resulting macrostate.** The OH is not a new physical law; it is the chosen level of description 
for this study. If a different set of macroscopic descriptors were chosen, the grouping could change.

## Applying the Multiplicity Formula to All Three Macrostates
For the current Q = 3, M = 4 system, there are three possible OH-defined macrostates.

**OH 1**
(1, 3, 0, 0)
Its multiplicity is

W = 4! / (1! 3! 0! 0!)
  = 4

**OH 2**
(2, 1, 1, 0)
Its multiplicity is

W = 4! / (2! 1! 1! 0!)
  = 12

**OH 3**
(3, 0, 0, 1)
Its multiplicity is

W = 4! / (3! 0! 0! 1!)
  = 4

The total number of microstates obtained from the macrostate multiplicities is therefore

4 + 12 + 4 = 20
This agrees exactly with the stars-and-bars result:

Omega = 20
This agreement provides an important internal consistency check.

## Microstate Probability and Macrostate Probability
If all accessible microstates have equal a priori probability, then every individual microstate has probability

P(microstate) = 1 / Omega
For the current system,

P(microstate) = 1 / 20 = 0.05
However, the macrostates are not equally probable.

A macrostate containing W microstates has probability

P(macrostate) = W / Omega
Therefore:

Macrostate	Multiplicity W	Probability W/Omega
(1, 3, 0, 0)	4	0.20
(2, 1, 1, 0)	12	0.60
(3, 0, 0, 1)	4	0.20
This illustrates a fundamental distinction:

Equal probability of accessible microstates does not imply equal probability of macrostates.

The probability of a macrostate depends on its multiplicity.

## Validity Conditions for an Occupation Macrostate
Not every arbitrary tuple

(N_0, N_1, ..., N_Q)
represents an allowed occupation macrostate.

It must satisfy two conservation conditions.

Condition 1: Count All Sites
Every site must belong to exactly one occupation category:

sum(N_n) = M
or

N_0 + N_1 + ... + N_Q = M
For the macrostate

(2, 1, 1, 0)
we have

2 + 1 + 1 + 0 = 4
which correctly gives
M = 4

Condition 2: Count All Quanta
The occupation counts must also contain exactly Q quanta:

sum(n * N_n) = Q
or

0*N_0 + 1*N_1 + 2*N_2 + ... + Q*N_Q = Q
For

(2, 1, 1, 0)
we obtain

0(2) + 1(1) + 2(1) + 3(0)

= 3
Therefore the macrostate satisfies both constraints.

## Connection to the QB Code
These two mathematical constraints are exactly the quantities checked in the microstate-analysis code.

The condition

N_0 + N_1 + ... + N_Q = M
corresponds to

occupation_history.sum(axis=1) == M
The condition

0*N_0 + 1*N_1 + ... + Q*N_Q = Q
corresponds to

occupation_history @ np.arange(Q + 1) == Q
where In NumPy, @ performs matrix multiplication
assert np.all(occupation_history @ np.arange(Q + 1) == Q)
Thus the assertions in the Python routine are not merely programming checks.

They directly express the two physical counting constraints:


Every lattice site must be accounted for.
Every energy quantum must be accounted for.

## Initial Counting Cheat Sheet
Question	Objects	Boxes / Sites	Method	Formula
How many total QB microstates exist?	Indistinguishable	Distinguishable  Stars & Bars	Omega = C(Q+M-1,Q)
How many microstates realize a specified occupation macrostate?	Occupation assignments	Distinguishable	Multinomial	W = M! / product(N_n!)
What is the probability of one microstate under equal a priori probabilities?	Accessible microstates	—	Microcanonical probability	P = 1/Omega
What is the probability of a macrostate?	Microstates within that macrostate	—	Multiplicity / total	P = W/Omega
This table should be expanded as additional types of counting problems are encountered.

## Recommended Decision Process
When encountering a new counting problem, do not immediately search memory for a formula.

Instead, work through the following sequence.

1. What exactly am I counting?
All possible states?
One particular class of states?
Selections?
Arrangements?
Ordered sequences?
2. Are the objects, such as quanta, distinguishable?
Yes / No
3. Are the boxes or sites distinguishable?
Yes / No
4. What occupancy restrictions apply?
Empty allowed?
Multiple occupancy allowed?
Maximum occupancy?
Exactly one per box?
5. Does order matter?
Yes / No
6. Only now choose the counting method.
This approach reduces counting problems to classification problems.

Instead of asking

"Which formula do I remember?"

ask

"What exactly is being counted, and what makes two outcomes different?"

Once that question is answered correctly, the appropriate formula is often much easier to recognize.

## Two Core Formulas for the Present QB Work
For the current statistical-mechanics problem, two formulas should be kept clearly separated.

Total Accessible Microstates
Omega = C(Q + M - 1, Q)
This answers:

How many total microstates are accessible to Q indistinguishable quanta distributed among M distinguishable sites?

Multiplicity of One Occupation Macrostate
W = M! / product(N_n!)
This answers:

Given a particular occupation macrostate, how many distinct labeled microstates realize that macrostate?

These formulas answer fundamentally different counting questions.

For Q = 3 and M = 4:

Omega = 20
and the three macrostate multiplicities are

W = 4, 12, 4
with

4 + 12 + 4 = 20
providing the consistency check.

## Key Principle
The most useful habit in combinatorial counting is:

Classify first. Calculate second.

Identify the objects, determine whether they are distinguishable, determine whether the containers are distinguishable, 
identify the occupancy restrictions, and clearly state what constitutes a different outcome.

Remember:
What are the objects?
What are the containers?
Are the objects distinguishable?
Are the containers distinguishable?
What occupancy restrictions apply?
What constitutes a different outcome?
Only then choose the formula.

ONLY then select the formula.


# Appendix A

# The Multinomial Counting Problem

*A counting principle for statistical mechanics*

## 1. Summary

Suppose `N` **distinguishable objects** are assigned to `k` distinct categories, with specified populations

```text
n_1 + n_2 + ... + n_k = N
an example would be distinguishable objects: lattice sites;  distinct categories: number of quanta 0, 1, 2, etc
another example would be distinguishable objects: boxes; distinct categories: number of balls 0, 1, 2, etc
```

The number of distinct assignments that preserve these populations is the **multinomial coefficient**:

```text
W = N! / (n_1! * n_2! * ... * n_k!)
  = N! / product(n_i!, i = 1 to k)
```

- `N!` counts orderings of all the distinguishable objects.
- Each `n_i!` removes orderings within category `i` that do not change category membership.
- `W` counts distinct assignments consistent with the specified population distribution.

In statistical mechanics, categories may represent energy levels, spin states, or lattice points, etc. 
 The **population distribution** specifies how many particles occupy each category; the **multiplicity** counts
 how many microscopic assignments realize it.

## 2. Worked example

Consider five distinguishable particles, `A, B, C, D, E`, assigned to three distinct energy levels with populations

```text
(n_0, n_1, n_2) = (2, 2, 1)
```

**Step 1:** Choose two of the five particles for level 0:

```text
C(5, 2) = 5! / (2! * 3!) = 10
```

**Step 2:** Choose two of the remaining three particles for level 1:

```text
C(3, 2) = 3! / (2! * 1!) = 3
```

**Step 3:** Assign the last particle to level 2: one choice.

By the multiplication principle,

```text
W = 10 * 3 * 1 = 30
```

Equivalently,

```text
W = 5! / (2! * 2! * 1!) = 30
```

Two example assignments are:

| Energy level | Assignment 1 | Assignment 2 |
|---|---|---|
| `epsilon_0` | A, B | A, C |
| `epsilon_1` | C, D | B, E |
| `epsilon_2` | E | D |

Both have the same populations, but they are different microscopic assignments. Merely changing the *order in which we list* A and B within the same level does not create a new assignment.

## 3. Derivation

### Method A: Permutations and overcounting

1. Arrange all `N` distinguishable objects in a sequence. There are `N!` such orderings.
2. Partition each sequence into consecutive blocks of sizes `n_1, n_2, ..., n_k`. Interpret block `i` as category `i`.
3. Each category assignment appears more than once: the `n_i` objects in block `i` can be reordered in `n_i!` ways without changing category membership.
4. These internal reorderings are independent, so every distinct assignment is counted exactly `n_1! n_2! ... n_k!` times.
5. Divide to remove the overcounting:

```text
W = N! / (n_1! * n_2! * ... * n_k!)
```

**Key idea:** Count all orderings first, then remove the redundant orderings that leave category membership unchanged.

### Method B: Successive combinations

Choose the members of each category in turn:

```text
W = C(N, n_1) * C(N - n_1, n_2)
    * C(N - n_1 - n_2, n_3) * ...
```

Writing the combinations as factorial ratios produces telescoping cancellation:

```text
W = [N! / (n_1! * (N - n_1)!)]
    * [(N - n_1)! / (n_2! * (N - n_1 - n_2)!)] * ...
  = N! / product(n_i!, i = 1 to k)
```

Thus, multinomial counting is a sequence of ordinary combination problems.

## 4. Why it matters in statistical mechanics

For `N` distinguishable particles assigned to `k` distinct, nondegenerate energy levels, a population distribution must satisfy

```text
sum(n_i) = N
```

If total energy is fixed, it must also satisfy

```text
sum(n_i * epsilon_i) = E
```

For an allowed population distribution, its multiplicity is

```text
W({n_i}) = N! / product(n_i!)
```

When these counted microstates are equally weighted, the corresponding Boltzmann entropy is

```text
S = k_B * ln(W)
```

For the worked example, this gives `S = k_B * ln(30)` for the specified population macrostate under those assumptions.

**Important distinction:** The multinomial coefficient tells us how many microscopic assignments realize a *given* population distribution. It does not by itself determine the equilibrium distribution. That requires the physical constraints and an appropriate probability model.

The simple formula also assumes distinguishable objects, distinct categories, and no additional occupancy restrictions or unaccounted degeneracies. Identical quantum particles require different counting rules.

## 5. References

1. **East Tennessee State University, Section 1.9: Multinomial Coefficients.** [Lecture notes (PDF)](https://faculty.etsu.edu/gardnerr/Intermediate-Prob-Stats/notes-DeGroot4/DeGroot4-1-9.pdf). A useful treatment of successive-combination counting and the general formula.
2. **Mathematics LibreTexts, Section 23.2: Multinomial Coefficients.** [Read the chapter](https://math.libretexts.org/Bookshelves/Combinatorics_and_Discrete_Mathematics/Elementary_Foundations:_An_Introduction_to_Topics_in_Discrete_Mathematics_%28Sylvestre%29/23:_Binomial_and_multinomial_coefficients/23.02:_Multinomial_Coefficients). Relates combinatorial counting to the multinomial theorem.

## 6. Final takeaway

Given `N` distinguishable objects and specified populations `n_1, ..., n_k` in `k` distinct categories,

```text
W = N! / (n_1! * n_2! * ... * n_k!)
```

The formula counts assignments, not permutations *within* a category. In statistical mechanics, it connects a specified macrostate to the number of microscopic assignments that realize it, laying the groundwork for multiplicity, entropy, and equilibrium reasoning.

