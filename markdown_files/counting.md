Counting Methods for Statistical Mechanics
Introduction
Many counting problems in statistical mechanics become difficult not because the arithmetic is difficult, but because several different questions must be answered before selecting the correct counting formula.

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

Once the nature of the objects, containers, and restrictions has been identified, the appropriate counting method usually becomes much clearer.

A Systematic Counting Procedure
Before applying any counting formula, answer the following questions.

Step 1: What exactly am I counting?
Examples include:

all possible microstates,
the microstates belonging to one particular macrostate,
selections of objects,
arrangements of objects,
or ordered sequences.
This question should come first because different counting problems involving the same physical system can require completely different formulas.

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

The Current QB Example
Consider the finite system

Q = 3 quanta
M = 4 lattice sites
The quanta are indistinguishable.

The lattice sites are distinguishable.

A site may contain zero or more quanta.

The total number of quanta is conserved.

Therefore every microstate satisfies

n_1 + n_2 + n_3 + n_4 = 3
with

n_i >= 0
Two important but different counting questions can now be asked.

Problem A: How Many Total Microstates Exist?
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
Therefore the system has exactly

Omega = 20
accessible microstates.

This agrees with direct hand enumeration.

Mental Trigger for Stars and Bars
When the problem says, in effect,

Distribute Q indistinguishable objects among M distinguishable boxes, allowing zero or more objects in each box,

think:

Stars and bars.

For the QB problem:

stars represent quanta,
boxes represent labeled lattice sites,
and bars separate the occupations of neighboring boxes in the counting representation.
Problem B: How Many Microstates Belong to One Specified Macrostate?
Now suppose the occupation macrostate is already known.

An occupation macrostate is written

(N_0, N_1, ..., N_Q)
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

Given this occupation pattern, how many ways can these occupations be assigned to the four distinguishable lattice sites?

This is a multinomial counting problem.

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

Applying the Multiplicity Formula to All Three Macrostates
For the current Q = 3, M = 4 system, there are three possible occupation macrostates.

Macrostate 1
(1, 3, 0, 0)
Its multiplicity is

W = 4! / (1! 3! 0! 0!)

  = 4
Macrostate 2
(2, 1, 1, 0)
Its multiplicity is

W = 4! / (2! 1! 1! 0!)

  = 12
Macrostate 3
(3, 0, 0, 1)
Its multiplicity is

W = 4! / (3! 0! 0! 1!)

  = 4
The total number of microsta+tes obtained from the macrostate multiplicities is therefore

4 + 12 + 4 = 20
This agrees exactly with the stars-and-bars result:

Omega = 20
This agreement provides an important internal consistency check.

Microstate Probability and Macrostate Probability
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

Validity Conditions for an Occupation Macrostate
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

Connection to the QB Code
These two mathematical constraints are exactly the quantities checked in the microstate-analysis code.

The condition

N_0 + N_1 + ... + N_Q = M
corresponds to

occupation_history.sum(axis=1) == M
The condition

0*N_0 + 1*N_1 + ... + Q*N_Q = Q
corresponds to

occupation_history @ np.arange(Q + 1) == Q
Thus the assertions in the Python routine are not merely programming checks.

They directly express the two physical counting constraints:

Every lattice site must be accounted for.
Every energy quantum must be accounted for.
Initial Counting Cheat Sheet
Question	Objects	Boxes / Sites	Method	Formula
How many total QB microstates exist?	Indistinguishable	Distinguishable	Stars and bars	Omega = C(Q+M-1,Q)
How many microstates realize a specified occupation macrostate?	Occupation assignments	Distinguishable	Multinomial	W = M! / product(N_n!)
What is the probability of one microstate under equal a priori probabilities?	Accessible microstates	—	Microcanonical probability	P = 1/Omega
What is the probability of a macrostate?	Microstates within that macrostate	—	Multiplicity / total	P = W/Omega
This table should be expanded as additional types of counting problems are encountered.

Recommended Decision Process
When encountering a new counting problem, do not immediately search memory for a formula.

Instead work through the following sequence.

1. What exactly am I counting?
All possible states?
One particular class of states?
Selections?
Arrangements?
Ordered sequences?
2. Are the objects distinguishable?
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

Two Core Formulas for the Present QB Work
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

Key Principle
The most useful habit in combinatorial counting is:

Classify first. Calculate second.

Identify the objects, determine whether they are distinguishable, determine whether the containers are distinguishable, identify the occupancy restrictions, and clearly state what constitutes a different outcome.

Only then select the formula.