# Optional coefficient search


Run from a scratch copy of this directory with NumPy and SciPy installed.

~~~sh
mkdir -p trials
MINI_RESULTS_DIR="$PWD/trials" python3 -B -I refine.py 58 26 62 57 33
python3 -B -O -I -S ../verify_c22a_v1.py trials/trial_57_33.json
~~~

The search starts from the earlier degree-38 field in **start.json**. It expands $F$ to degree 58 and $Q$ to bidegree $(58,26)$ in shifted Chebyshev coordinates. A regularized Newton iteration with backtracking minimizes $\log V-\tfrac34\log H$ with a decreasing logarithmic barrier enforcing $E>3\cdot10^{-5}$ on a sample grid. It uses 62 iterations and a $210\times112$ Jacobi quadrature for the helicity. A weighted least-squares projection of $E^{-1/4}$ onto the $(57,33)$ space with weight $r^2(1-r)^2(1-s^2)\Phi E$ then supplies $P$. All coefficient arrays are rounded to multiples of $10^{-12}$. The lower-degree auxiliary trial is diagnostic. The floating-point search can vary by platform. Only the archived integer arrays and exact arithmetic establish the finite claim.

The supplied starting field adapts [Pinho's data](https://github.com/rpinho/math/tree/98b7a3a4e803a7f08d8430c9cc6601c445ba3327/c22a). After the search, the comparison target alone was tightened from 856883082434/10¹¹ to 8568830824320/10¹² using the verifier's upward fourth-root bound. The resulting file in the parent directory passed the strict comparison at this final target. The optimizer writes its own trial targets and does not reproduce this separate final adjustment.
