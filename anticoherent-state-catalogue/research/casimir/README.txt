Pure AC states, 31 to 100 qubits
================================

The proof and its connection to van Meer et al., arXiv:2612.19024v1,
Lemma 3.1 and Lemma A.4, are in index.html. The two-copy cutoffs were
computed for this catalogue. They are upper bounds on physical AC order.

For every n, certificates.json stores one record.
  upper           Highest order consistent with this linear relaxation.
  excludedOrder   First excluded order, upper + 1.
  dual            Integers y_l in increasing rank l = 1,...,n.
  primal          Rational probabilities in decreasing order of allowed
                  total spin J = n, n-2, ..., n mod 2.

Run python3 verify.py with certificates.json in the same directory.
No third-party libraries are required. The verifier evaluates the exact
6j factorial sum, checks sign, degree, norm and orthogonality in the
two-spin trace, then proves strict separation of every allowed spin
channel at excludedOrder. At order upper, it checks that the primal
probabilities are normalized and give nonnegative multipole norms
vanishing at ranks 1,...,upper. Such probabilities only demonstrate
feasibility of the relaxation. They do not prove existence of a state.

Optional regeneration with python3 search.py requires NumPy and SciPy.
This overwrites certificates.json. Run verify.py after regeneration.
Different optimizer versions can produce different valid separating
vectors. No floating-point search result is used as proof.
