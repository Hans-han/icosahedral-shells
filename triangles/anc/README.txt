Hans Han | 13 December 2026
A sharp triangle bound for contact graphs of near-regular icosahedral shells

In this directory run python3 -B run.py. Use Python >=3.9 with assertions
enabled and a C++17 compiler (GCC or Clang). Set CXX to the compiler path if
needed. No nonstandard Python modules or network access are required.
python3 -B run.py --sanitize adds undefined-behavior checks to both C++
executables. The supplied verification.txt records this second command.

octa.py             Template bounds and 46-site example, Section 5
K4.xyz              Rounded visualization coordinates, not proof input
pair.cpp            Contact type and center distance cover, Section 2
reflection.py       Reflection and angular inequalities, Section 3
fan.cpp             Nested covers for incident triangles, Section 4
compression.py      1035 pair intervals for the exact example, Section 5

The XYZ file uses Ar only as a display label. Scale is the pair equilibrium
distance. Each of the four centers is listed before its nine private
vertices after the six shared sites. Octa.py checks the displayed rounding
when the file exists, or regenerates it when absent.
The integer tests use a Cartesian grid of one millionth. Box counts in
pair.cpp and fan.cpp are visits, not probabilities. The checks do not
formally verify the geometric reductions. The compression calculation
concerns only an isolated system with no cutoff or volume constraint.
