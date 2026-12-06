# PDE workflows (Unit III)

The PDE tab provides general scalar linear PDE tools. It contains no exercise
presets or stored exercise answers. Every coefficient, domain, boundary value,
initial condition and grid comes from the input fields.

## Start

1. Save your current session, then reopen the updated program.
2. Select PDE and choose a workflow. Relevant groups appear automatically.
3. Enter formulas with explicit multiplication; use x,y for steady problems and
   x,t for evolution. If a lesson uses y as time, rename it to t in your inputs.
4. Show equations previews classification, a steady system, or the first time
   step. Run PDE workflow calculates the solution.
5. Inspect Tables, Plots, Report / formulas, and Rendered equations.
6. Export equations produces explanatory LaTeX. Save session preserves inputs,
   results, history and datasets. Slice datasets can be sent to Data / analysis.

Existing sessions load without PDE fields, and no saved result is migrated or
recalculated by installation.

## Classification and partial differences

Canonical equation:
A*u_xx + B*u_xy + C*u_yy + D*u_x + E*u_y + F*u = G.

The discriminant is B^2-4*A*C. Its sign gives the local type at each user-specified
point. All principal coefficients zero is reported as degenerate/lower order.
This is sampled classification, not a proof of type over an entire domain.

An optional u(x,y) formula enables analytic-versus-FD checks of u_x, u_y, u_xx,
u_yy and u_xy. Central, second-order forward, and second-order backward stencils
are available. Mixed derivatives use tensor products of first-derivative
weights. Evaluation points and hx,hy are entered by the user.

## Elliptic 2D

Enter the canonical coefficients, rectangle limits, and hx,hy. The interior uses
central differences (nine points when the mixed term is present).
The program checks ellipticity at interior nodes, assembles the equations,
eliminates prescribed values and solves the reduced system.

Boundary form: alpha*u + beta*D_b(u) = gamma.
- Coordinate convention: increasing x on vertical sides; increasing y on
  horizontal sides (the convention used by the rectangular examples).
- Outward normal convention: signs follow the outward normal.
- Beta=0 is Dirichlet; alpha=0 is Neumann; otherwise Robin.
- Boundary derivatives use second-order one-sided differences when a central
  stencil is unavailable.
- At a corner, Dirichlet data take precedence; conflicting Dirichlet values are
  rejected. Two derivative/Robin rows are averaged. The individual edge residual
  table shows when a corner closure does not satisfy each edge separately.
- Pure Neumann or other singular systems are rejected rather than silently
  assigned an arbitrary constant.

Optional convex polygon edges:
x1;y1;x2;y2;alpha;beta;gamma
One edge per line, forming a closed counterclockwise chain. These rows override
the rectangle boundary fields and always use the OUTWARD normal derivative:
D_n(u)=n_x*u_x+n_y*u_y.

Vertices must lie on the bounding grid. The polygon must be convex, and each
interior stencil must fit in the domain. Nonconforming cut-cell geometries are
explicitly rejected. A boundary derivative requires three aligned nodes.
This supports inclined straight sides on suitable Cartesian meshes, not an
arbitrary-domain meshing engine.

Outputs include a labeled mesh, node order, generated row equations, reduced
matrix and RHS, iteration history, residuals, field map, spatial derivatives,
and a selected y-slice with u and u_x. Unsupported derivative stencils are N/A.

Limits: at most 625 bounding grid nodes; dense educational matrices. Classification
at nodes alone does not establish ellipticity between nodes.

## Heat and wave equations

Heat:
d(x,t)*u_t = a*u_xx + b*u_x + c*u + mixed*u_xt + source.

Wave:
m(x,t)*u_tt + d*u_t = a*u_xx + b*u_x + c*u + mixed*u_xt + source.

For undamped second-order evolution, enter d=0. Wave and Hyperbolic 1D require m>0 and mixed^2+4*m*a>=0, sampled at all grid nodes and levels.
Heat requires nonzero d. A negative a/d is backward diffusion, not a standard
well-posed forward heat problem.

Initial function gives u(x,t0); wave also requires u_t(x,t0).
The optional heat relation alpha(x)*u+beta(x)*u_t=gamma(x) is converted to a
spatial system by substituting the PDE. That relation mode currently requires
mixed=0. The program reports initial/boundary incompatibility. Default policy
retains initial endpoint data and applies boundary conditions at t>t0; strict
compatibility can instead be required.

Endpoint boundary form is alpha*u+beta*u_x=gamma, with INCREASING-x derivatives
at both ends. Expressions can depend on x,t.

### Time schemes

- Explicit heat: forward time, central spatial differences.
- Explicit wave: central time, central space, with initial velocity used to
  eliminate the fictitious previous time level.
- Weighted implicit: theta is the OLD-level spatial weight; 1-theta is the
  NEW-level weight. theta=0.5 averages the two.
- Reaction "Old level" follows the lecture's explicit reaction convention.
  "Weighted" uses the same old/new weight for c*u as for spatial derivatives.
- Coefficients and source are evaluated at t_n (including time-dependent ones).
  This is documented old-time forcing, not trapezoidal source integration.
- A nonzero mixed u_xt coefficient creates a coupled mass matrix even when the
  selected spatial method says Explicit.
- The wave implicit formula follows the lesson's old/new spatial weighting;
  it is not advertised as a second-order Newmark scheme.

Basic explicit diffusion ratio max(a/d)*dt/hx^2 must be <=1/2, and basic wave CFL
max(sqrt(a/m))*dt/hx must be <=1. Default behavior rejects a failed check;
"Warn and run" allows an intentional investigation. These tests alone do not
guarantee stability when advection, reaction, mixed terms or boundary closures
are present. Nor is every implicit scheme unconditionally stable. For standard
diffusion, new-level weight >=1/2 is the usual unconditional-stability range.

Choose any Worked time-step index when solving to see its actual reduced matrix,
RHS and row equations. Equation-only preview uses step 1. All solution time
levels and algebraic residuals are tabulated; plots include slices, u with u_x,
a space-time field, grid and stencil. All time slices are reusable datasets.
An optional exact formula provides an independent error comparison.

Limits: 201 spatial nodes and 50,000 space-time values. Steps must divide the
specified intervals. This is a 1D spatial evolution solver, not a 2D-in-space
transient solver.

## Formula conventions and discrepancies in the supplied notes

The implementation derives coefficients rather than copying printed arithmetic:
- A second-order backward approximation to the FIRST derivative is
  (3*u_N-4*u_(N-1)+u_(N-2))/(2*h).
  The h^2 denominator printed in Unit III-B p.13 is not the first derivative.
  Consequently, examples that propagate that printed boundary formula will
  differ from the program's mathematically consistent results.
- The same denominator matters for the wave Robin boundary examples.
- A normal derivative specifies one directional combination, not independent
  values of u_x and u_y.
- Basic heat/wave stability limits cannot be applied unchanged to every PDE
  containing additional terms.
- Initial/boundary incompatibilities are reported, never silently repaired.

## Validation

Run:
python -B -m unittest discover -p "test_*.py"
python -B check_pde_gui.py

Tests use independent manufactured solutions and convergence checks for variable
coefficients, mixed derivatives, coordinate/normal Robin data, inclined edges,
heat time weighting, wave initialization/damping, and input rejection.
The hidden GUI test verifies the actual worker, all rendered equation pages,
plots, LaTeX exports, saved sessions and legacy sessions.

## PDE slice / derivative viewer

Use **PDE > Slice / derivative table and plot...** to post-process a solved PDE
without rerunning it. This opens a separate window. It never replaces the main
window's inputs, solution, datasets or table history.

Choose **Use current PDE result**, or **Load source session...** to read a saved
session without loading it into the main window.

- Steady solutions: fix x or y at a stored grid coordinate; choose u, u_x or u_y.
- Evolution solutions: fix t for a spatial slice or x for a time trace; choose
  u or u_x. Time is named t, so there is no u_y in this workflow.
- No off-grid interpolation is performed.
- Reconstruction uses stored nodal values, central differences where possible,
  otherwise second-order one-sided differences. Unavailable stencils are N/A.

Value-source choices:
1. **Reconstructed only**: show values obtained from the stored nodal solution.
2. **Use boundary data where determined**: use prescribed values or derivatives
   only when the requested quantity is uniquely determined by the matching BCs.
   A Robin-derived derivative uses the stored u value and is labeled accordingly.
   Where no suitable BC exists, retain the reconstruction and label that source.
3. **Compare both**: plot the selected values together with reconstructed values.

At corners, the report explicitly identifies overlapping conditions and any
difference between the boundary value and reconstructed slope. Selecting a
boundary derivative does not change the original Dirichlet-priority or averaged
corner solution. It is a distinct post-processing convention.
Inconsistent derivative constraints produce N/A, not a silently chosen edge.
A single inclined normal derivative does not generally determine u_x or u_y;
two independent consistent directional constraints may determine both.

Tables retain the selected, reconstructed and boundary-derived values, their
difference, per-point source labels, and notes. Orange squares identify selected
boundary values in the plot; circles identify reconstructions. Lines join
tabulated points and do not represent a fitted curve.

Export buttons produce a CSV table, PNG plot, text report, and separate slice
JSON with source fingerprint and chosen settings. Source workbench-session files
are protected from slice overwrite. Slice JSON is an audit/export artifact, not
a replacement workbench session.

New PDE runs freeze solve-time inputs with the result. Legacy sessions are not
rewritten: boundary settings must match the equations saved with the result
before boundary-derived values are allowed. If they do not match, reconstruction
remains available; load the original source session for boundary processing.

## General mixed hyperbolic evolution

Choose Hyperbolic 1D for m*u_tt+d*u_t=a*u_xx+b*u_x+c*u+mixed*u_xt+source.
Wave remains a compatible name for existing sessions. Negative a is allowed
when mixed^2+4*m*a is nonnegative. No exercise-specific coefficients are used.
The existing centered-time recurrence and ghost-level initial-velocity
elimination are used; Explicit still couples nodes when mixed is nonzero.
Weighted implicit uses the stated OLD-level theta (0.5 averages old/new space).

The program reports characteristic speeds (-mixed +/- sqrt(mixed^2+4*m*a))/(2*m),
incoming-field counts at each endpoint, and the characteristic Courant number.
This interface has one scalar boundary equation at each end. When characteristic
counts do not support that arrangement, it does not claim a well-posed continuous
initial-boundary problem. Repeated characteristics are also flagged.

A frozen principal Fourier check samples 256 nonzero phases through pi for
mixed/hyperbolic runs, using the actual centered recurrence and selected theta.
Root modulus above one detects principal-part amplification. Negative a can
produce unstable grid-scale modes despite real continuous characteristics.
A passing sampled check does not certify boundaries, variable coefficients,
lower-order terms, or smoothness. This is not a new upwind discretization.

Reject unsafe stops on these diagnostics. Warn and run intentionally permits
formal finite-difference calculations with all warnings retained in reports.
It does not turn an unstable scheme or questionable boundary setup into a
validated continuum solution. Keep initial data preserves supplied values and
velocities; Require compatibility rejects displacement OR velocity mismatches.
The velocity compatibility table gives each differentiated endpoint residual.

Export Space-time solution for all grid values, Time-step checks for algebraic
residuals, Hyperbolic characteristics and Frozen principal amplification for
method diagnostics, plus Initial velocity boundary compatibility. Export the
worked time-step matrix/RHS/equations by setting Worked time-step index before
solving. Save report and Export equations retain the explanatory formulas.
Saved sessions are never migrated or recalculated by installing this update.

## Review against the professor's finite-difference notes

Unit III-A slides 7-9 (PDF pages 4-5 in the two-slide handout) give the
second-order first-derivative denominator 2h and the central mixed stencil
with denominator 4*hx*hy. Unit III-B slide 19 gives old/new spatial weighting;
slides 28-31 retain a central second time derivative and eliminate the initial
ghost level with the velocity condition. The current wave recurrence follows
these components. Mixed implicit examples are not worked in the supplied
slides: using the central mixed stencil at the old level is an explicitly
stated extension, not a claim of a uniquely prescribed exercise answer.

Part B slide 13 prints h_x^2 in a first-derivative boundary expression, and
slide 28 propagates that scaling in its Robin coefficients. This conflicts
with the Part A first-derivative formula and dimensional/Taylor consistency.
The program retains the mathematically correct 2h denominator. Do not switch
to h^2 merely to reproduce those printed coefficients.

The broad unconditional-stability statement on Part B slide 19 is not a
stability theorem for every mixed PDE or every centered wave recurrence.
Keep the computed characteristic and amplification diagnostics. A scheme
can follow the displayed lecture construction and still have limitations.
No numeric solver change was warranted by this notes comparison; the explicit
mixed space-time stencil is now included in newly generated equations.
