This project is aimed at creating a database of 2D and 3D HOIP perovskite structures that automatically updates when run. 
It contains the topology classifier, the ISOPY routine, and the parent generation programs, the latter two are a WIP.
Edits/additions that need to be made:
1. Python routine that downloads new files off the CSD, runs them through ISOCIF using ISOPY, then runs them through the topology classifier.
2. ISOPY which interacts with ISOCIF so that it can accurately detect disorder.
3. ParentGeneration routine that works for corrugated 2D perovskites and multiple halide atoms.
4. ISOPY method 4 routine and method 2 subgroup routine.
5. Check time for requests in ISOTROPYSUITE
