# Low-Rank-Spectral-Method-for-Radiative-Transfer-Equation-Matlab-Code
Matlab code for a high-order energy-dissipative low-rank spectral method for the radiative transfer equation
Energy-dissipative low-rank spectral methods for radiative transfer
===================================================================

MATLAB research code for the time-dependent linear radiative transfer equation
on a two-dimensional rectangular domain, with directions on the unit sphere and
homogeneous inflow boundary conditions. The repository includes a full-rank
reference solver and a reduced solver with a fixed angular Galerkin basis.

The spatial discretization uses orthonormal Legendre polynomials and upwind
boundary fluxes. The discrete ordinates use Gauss–Legendre quadrature in the
polar cosine and a composite midpoint rule in the azimuth. Both solvers advance
the coupled stages of the two-stage, third-order Radau IIA method with sparse LU
or preconditioned GMRES.

The reduced angular space retains the isotropic scattering mode. Its remaining
basis vectors are selected by SVD of weighted initial and source coefficients
and, when needed, candidates formed by the transport and boundary velocity
multipliers. The angular basis is held fixed throughout each solve.

Requirements
------------

- MATLAB with sparse linear algebra, tables, and graphics. The bundled EPS
  figures were exported with MATLAB R2025a, which is the recommended release for
  reproducing the runs.
- Write access to the project directory if you run the convergence drivers that
  export tables.
- A MATLAB desktop session for interactive figures. The two energy functions
  accept doPlot = false for noninteractive runs.

The source files use built-in MATLAB functions for assembly, projection, sparse
linear solves, and plots. The exact minimum MATLAB release and GNU Octave
compatibility have not been established.

Quick start
-----------

Clone or download the repository, open its root as the MATLAB current folder,
and add the solver directory to the MATLAB path:

    addpath(fullfile(pwd, 'matlab'));

    % Two source-free steps with the same grid and default initial condition.
    [tFull, EFull, HFull] = main_Energy(4, 0.05, 1, 'lu', false, 0.1, [], 2, 8);
    [tLow,  ELow,  HLow]  = main_Energy_low_rank(4, 0.05, 1, 8, false, 'lu', 0.1, [], 2, 8);

    % Check completion and inspect the final energies.
    assert(isequal(tFull, tLow) && tFull(end) == 0.1);
    assert(all(HFull.accepted) && all(HLow.accepted));
    disp(table(tFull, EFull, ELow, 'VariableNames', {'Time', 'FullRankEnergy', 'LowRankEnergy'}));

The example uses spatial degree 4, 16 angular ordinates, and reduced dimension
8. Use r = Nr*Nc for a full-dimensional angular-basis comparison.

Experiment drivers
------------------

matlab/main_N.m, matlab/main_N_low_rank.m
    Manufactured-solution spatial convergence in weighted space-angle L2 and
    sampled maximum norms

matlab/main_T.m, matlab/main_T_low_rank.m
    Manufactured-solution temporal convergence with a third-order reference line

matlab/main_Energy.m, matlab/main_Energy_low_rank.m
    Source-free energy histories and per-step residual and dissipation
    diagnostics

matlab/main_Dissipation_low_rank_tau.m, matlab/main_Dissipation_low_rank_epsilon.m
    Energy decay across different timestep sizes or transport scaling parameters

matlab/main_CPU_Time.m
    Full-rank and reduced CPU time, relative solution and energy errors, and
    time savings

matlab/main_line_source.m
    Regularized line source with scattering, including radiation mass, escape
    rates, and field snapshots

matlab/main_crossing_beams.m
    Crossing beams in vacuum with a characteristic reference at the selected
    angular quadrature

The convergence drivers and main_CPU_Time are called without input arguments.
Edit the configuration near the top of the appropriate .m file, then call the
driver from MATLAB. The convergence drivers for the reduced method also write
tab-separated tables beside their source files.

    [spatialL2, spatialLinf, spatialTable] = main_N_low_rank();
    [temporalL2, temporalLinf, temporalTable] = main_T_low_rank();
    [summary, cpuSamples, curves] = main_CPU_Time();

For a smaller benchmark run:

    [lineSummary, lineCpu, lineCurves] = main_line_source('low_rank', 'quick');
    [beamSummary, beamCpu, beamCurves] = main_crossing_beams('low_rank', 'quick');

Use 'full' as the first argument to select the full-rank solver. The optional
second argument 'full' selects the standard experiment size. Use 'quick' to
check the benchmark workflow and plots, and refine space, time, and angle for
quantitative comparisons.

Parameters and outputs
----------------------

- N is the spatial polynomial degree in each direction. Nr and Nc are the polar
  and azimuthal node counts, respectively. Some convergence routines denote Nr
  by Nl.
- r is the dimension of the fixed angular subspace and satisfies 1 <= r <=
  Nr*Nc. epsilon controls the transport and scattering scales.
- The energy and benchmark drivers use an actual step size of T/nT, where nT =
  max(1, round(T/tau)). Use the returned Time vector or the reported step size
  when comparing runs.
- When passing a custom InitialData(X,Y,Zeta) to the energy solvers, use x nodes
  in a column and y nodes in a row. Zeta contains the x-direction velocities in
  a 1 x 1 x (Nr*Nc) array. The function may return either a two-dimensional
  isotropic field or values with one slice per ordinate.
- The fifth energy-solver output is cumulative loop CPU time. Requesting the
  sixth output also saves full-angle spectral coefficients for every accepted
  time level. The timing driver collects its timed samples in separate calls
  without requesting these coefficient histories.
- The first column of each time-by-method array in curves belongs to the
  full-rank solution. The remaining columns follow the reduced rank order.
  Common fields are Time, CPUSeconds, EfficiencyGainPct, RelativeSolutionL2,
  RelativeEnergyL2, and Energy.
- main_CPU_Time records loop CPU time with cputime. Matrix assembly, basis
  construction, LU factorization or preconditioner setup, and plotting lie
  outside the measured loop. Time savings are calculated as 100*(CPU_full -
  CPU_reduced)/CPU_full on matching time levels. Zero reference times yield
  undefined percentages.

Reproducibility
---------------

For small assembly, quadrature, and stage checks, run:

    resultsDir = fullfile(pwd, 'results', 'small_checks');
    if ~isfolder(resultsDir)
        mkdir(resultsDir);
    end
    checks = Check_RTE(resultsDir);
    disp(checks.pass);

The reference results are archived EPS figures and convergence tables from the
original package. They document the supplied runs. The crossing-beam
characteristic comparison uses the selected angular rule. Angular refinement is
needed to assess the effect of that quadrature on beam shape. For CPU
comparisons, record the angular rule, rank, solver, tolerances, MATLAB version,
and hardware alongside the reported times.

The release preparation verified that the English-comment version preserves
executable MATLAB text. MATLAB and Octave were unavailable during that check.

Repository layout
-----------------

- matlab/ contains the current experiment drivers and numerical routines.
- reference-results/ contains the archived figures and convergence tables.
- legacy/ contains historical utilities. The old CPU validator expects an
  earlier parameterized interface, and the positivity restoration utility checks
  the exact bytes of the original, untranslated package.

Citation
--------

If you use this code in research, cite the companion manuscript by Rong Yang,
Shimin Guo, Shuai Miao, and Liquan Mei, *A high-order energy-dissipative
low-rank spectral method for the radiative transfer equation*. Include the
repository URL and the commit used for your experiments.

Help and contributions
----------------------

Open a GitHub issue with the MATLAB release, the entry point and parameter
settings, and the error message or unexpected result. For a numerical or
performance issue, include a small reproducible case and specify whether the
timing includes setup. Pull requests can describe the algorithmic change and the
checks used to evaluate it.

License
-------

Please contact the authors for permission to reuse or redistribute the code.
