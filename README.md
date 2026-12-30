![USRA LOGO](images/USRA-Logo_blog.png)

# USRA
Uncertainty Site Response Analysis (USRA) performs equivalent elastic site response analysis considering probabilistic and non-probabilistic uncertainties

## Python project configuration

`usra.USRAProject.USRAProject` registers named ground motions and analysis cases.
Motions and the optional soil profile remain independent scientific objects;
registration holds references rather than copying numerical arrays. Case inputs
must have the `authoritative` role. Derived motions reference a registered
authoritative or derived source; external motions are independent comparisons.

Use `add_case`, `set_case_groundmotion`, and `set_solver_settings` to configure
a case, then construct `SiteResponseAnalysis.from_project(project, case_name)`
from `usra.SiteResponseAnalysis`. The existing `SRA` constructor remains
available. Optional `motion_id` and `case_id` keyword arguments preserve
existing identifiers; otherwise UUIDs are generated. `next_layer_number` and
`next_case_number` hold the naming counters for future project persistence;
explicitly named registrations do not consume them.

The project does not yet read or write `.usra` files or execute Monte Carlo
analyses. `results` and `results_outdated` are a minimal placeholder, not a
results API. Replacing a profile or changing a case assignment or settings
marks existing results outdated. In-place mutation of referenced scientific
objects or settings cannot currently be detected.
