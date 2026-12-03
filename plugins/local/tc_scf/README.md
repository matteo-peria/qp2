Transcorrelated SCF
===================

### Three-electron contribution

With `three_body_h_tc=True`, each spin Fock matrix includes its
three-electron contribution. The total Fock matrix combines the spin
matrices and their three-electron terms are therefore already present.
With the default `three_body_h_tc=False` and `noL_standard=True`,
TC-SCF includes the scalar three-electron energy in its reported total
and omits the explicit three-electron term from the orbital update.

### DIIS history and convergence

Each update offers its physical AO Fock and matching AO residual to DIIS.
An exact repeated pair keeps the history and uses the physical Fock. For a new
pair, DIIS examines the eigenvalues of the augmented Pulay matrix. It omits
directions with absolute eigenvalue below 1e-14 from the coefficient solve
and retains the stored pairs for the next update.

The fit uses full residual matrices in the original AO basis. The driver
judges orbital trials and convergence using the largest singular value of the
residual in orthonormal AO coordinates. The printed MO maximum remains a
diagnostic.

### Level-shift retries

When the fallback orbital update increases the residual by more than
10%, TC-SCF clears the DIIS history and tries up to five level shifts
from the saved incoming orbitals. It accepts the first shifted update
that lowers the incoming residual. If all attempts fail, it restores
both sets of incoming orbitals and checks convergence as usual.
Two consecutive rollbacks to the same orbitals, empty history and unchanged
ordinary shift terminate the calculation with a stagnation message and a
false convergence flag.
