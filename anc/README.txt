A sharp overlap threshold for icosahedral shells and a density bound for Lennard-Jones clusters
Hans Han

Use Python 3.9 or later, standard library only, without -O.
From this directory run
  python3 -B verify_frontier.py
  python3 -B verify_short.py

The first script imports verify_shell.py. It overwrites boundary19.csv
with an illustrative numerical realization of Theorem 1 at unit radius.
Rows are Cartesian coordinates with no header. Rows 1-2 are the centers,
3-4 the far poles, 5-9 the shared ring, 10-14 and 15-19 the outer rings.
The geometric construction in the text gives the exact coordinates.

verify_short.py reads force_data.txt (the rows defined in Section 7).
The scripts raise exceptions on failed checks. The displayed decimals
are informative. Finite certificates do not verify the analytic arguments
or the open conjecture. The manuscript discloses AI assistance.
