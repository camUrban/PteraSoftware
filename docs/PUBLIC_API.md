# Public API

This document describes how Ptera Software declares its public API, how it names internal code, who may use internal names, and how these rules are enforced. Read it before adding, renaming, or removing anything a user can reach, and before deciding whether a new class member needs a leading underscore.

## What the Public API Is

The public API is flat. Every public class and function is available at the package top level (for example, `ps.Airplane` after `import pterasoftware as ps`) and nowhere else. Every module and subpackage is internal, so the file layout can change without breaking users' code.

The public API is exactly these three things:

- **Public names**: the classes and functions listed in `pterasoftware.__all__`.
- **Public members**: every member of a public class whose name has no leading underscore, including the members it inherits from an internal parent.
- **Public parameters**: the parameter names and kinds of every public function, every public class's constructor, and every public method.

Deprecated members, deprecated parameters, and the deprecated modules at the old public paths (such as `pterasoftware.geometry`) keep working until they are removed, but they are not part of the public API.

`pterasoftware/__init__.py` loads each public name on first access. It keeps three records of the public names, which must agree: `__all__`, the imports in its `TYPE_CHECKING` block (which let type checkers see the lazily loaded names), and the `_LAZY_CALLABLES` table (which maps each public name to the internal module that defines it). Its `__dir__` returns `__all__`, so `dir(ps)` lists only the public names.

## Naming Rules

A leading underscore means one thing: the name is not part of the public API. It does not say who may read or write the name, which the [Access Rules](#access-rules) cover. Use an underscore only where it is needed to keep a name out of the public API.

The rules use these terms:

- A **public class** is a class listed in `pterasoftware.__all__`.
- An **internal parent** is a class in the package that a public class inherits from and that is not itself public. These are the six `Core` classes in `_core.py`, `CoupledUnsteadyProblem`, and `CoupledUnsteadyRingVortexLatticeMethodSolver`.
- An **internal-only class** is any other class in the package, such as `Panel`, `MuJoCoModel`, and `AnimationWriter`.
- A **backing slot** is a slot whose name is a property's name with a leading underscore, on a class that defines or inherits that property. For example, `_symmetric` backs `Wing.symmetric`.

| What is named                                                                  | Rule                                                                            |
| ------------------------------------------------------------------------------ | ------------------------------------------------------------------------------- |
| A module or package directly inside `pterasoftware/`, other than `__init__.py` | Starts with an underscore (`_trim.py`, `_geometry/`)                            |
| A module or package nested deeper                                              | No underscore (`_geometry/wing.py`)                                             |
| A module-level name in `pterasoftware/__init__.py`                             | No underscore if and only if it is in `__all__`                                 |
| A module-level name in any other module                                        | No underscore                                                                   |
| A member of a public class or an internal parent                               | No underscore if and only if it is a public member                              |
| A member of an internal-only class                                             | No underscore, unless it is a backing slot (`MuJoCoModel._model` backs `model`) |

Dunder names, imported names, function-local names, and members inherited from classes defined outside the package are exempt. The rules cover Python modules and packages, so data directories such as `_geometry/_airfoils/` are outside them. The deprecated modules at the old public paths keep their names until they are removed.

Two consequences are easy to miss:

- A module-level helper or constant needs no underscore, because its module is already internal.
- A member with no leading underscore on an internal parent is public on every public class that inherits it. For example, a helper method added to `CoreMovement` without an underscore joins the public API of `Movement`, `FreeFlightMovement`, and `AeroelasticMovement`.

## Access Rules

- **Inside the package and in tests**: any module in `pterasoftware/`, and any test, may import, read, call, and write any internal name, subject to the contracts in [Classes and Immutability](CLASSES_AND_IMMUTABILITY.md). Those contracts, not the underscore, decide who may write a value: only the class that owns a property writes its backing slot, and only the owning class changes an array's `writeable` flag.
- **Outside the package**: the scripts in `examples/`, `scripts/`, and `validation/`, the notebooks in `tutorials/`, and the Python code blocks in `README.md` use only public names, reached through the package top level.

## Parameter Rules

Every parameter of a public callable is keyword-only, except the subject parameters below, which are positional-only. Each one names the object that the call acts on, as in `ps.draw(solver)`. Because they are positional-only, their names are not part of the public API.

| Function                       | Positional-only parameters |
| ------------------------------ | -------------------------- |
| `save`                         | `path`, `obj`              |
| `load`                         | `path`                     |
| `draw`                         | `solver`                   |
| `log_results`                  | `solver`                   |
| `animate`                      | `unsteady_solver`          |
| `plot_results_versus_time`     | `unsteady_solver`          |
| `analyze_steady_trim`          | `problem`                  |
| `analyze_unsteady_trim`        | `problem`                  |
| `analyze_steady_convergence`   | `ref_problem`              |
| `analyze_unsteady_convergence` | `ref_problem`              |

Callables that were released with parameters that could be passed either way still accept both styles until v6.0.0. The `keyword_only` decorator in `_deprecation.py` handles this: it emits a `DeprecationWarning` for the style that will stop working, and it reports the v6.0.0 kinds to `inspect.signature`, so the API reference and the public API test already show them.

A new public callable has no released callers, so write the kinds directly in its signature with a bare `*`, as the `diagram` methods do, instead of decorating it. Write calls in the repository with the v6.0.0 kinds, so that they do not warn.

## Public Members

Every public member is a method or a property. A public class never has a public plain slot, because a caller could rebind it and it has no docstring for the API reference to show.

To expose a stored value, keep it in a backing slot and add a read-only property with a docstring. Return collections as tuples and set ndarrays read-only, as [Classes and Immutability](CLASSES_AND_IMMUTABILITY.md) describes. When code outside the class must update the value after construction, give the owning class a method that does the write (for example, `Airplane._record_loads` and `Wing._record_wake_points`), so that every write stays inside the owning class.

### Deciding Whether a Member Is Public

A member of a public class is public if any of these holds:

1. It echoes a constructor parameter or a `run` parameter, such as `Wing.symmetric` and the unsteady solver's `prescribed_wake`.
2. It is results data that a user reads after a solve, such as `Airplane.forces_W`, `AeroelasticUnsteadyProblem.listDeformationAnglesYRad_Wcsp_to_Wcs_ixyz`, and `FreeFlightUnsteadyProblem.operating_points`.
3. It describes an object the user built, such as `Wing.span`, `Wing.projected_area`, and `Wing.T_pas_Wn_Ler_to_G_Cg`.
4. It is an operation in a user's workflow, such as `run`, `diagram`, and `Wing.from_edge_points`.
5. A documentation page or a published release note promised it to users.

Everything else is internal. That includes the hooks one class calls on another, generation and validation steps, caches, and working state.

A property's setter is judged separately from its getter. It is public only if setting the value is an operation in a user's workflow.

The solvers follow the same criteria, with one result worth knowing. A solver keeps its working arrays and its copies of the problem's values internal, and it exposes the problem it solves through a read-only `steady_problem` or `unsteady_problem` property. The problem classes are the public routes to the `Airplane`s, the `OperatingPoint`, the time stepping parameters, and the results.

## No Internal Types in Public Annotations

No public annotation names an internal type, which is any class in the package that is not in `__all__`. This covers the parameter and return annotations of every public callable and the getter and setter annotations of every public property, including those inherited from internal parents. An internal type in a signature renders in the API reference as a class name the reader cannot look up, and it exposes an internal class to users' type checkers.

- Annotate with public types wherever the implementation allows.
- When an internal parent's property returns an internal type, override the property in the public child to narrow its return type, as `AirplaneMovement.wing_movements` and `UnsteadyProblem.movement` do.
- The check reads each annotation as source text and resolves its names in the defining module at runtime. A module that defines a public class or function therefore needs `from __future__ import annotations`, and a name imported only under `TYPE_CHECKING` is reported as unresolved.

There are two exceptions, both on `UnsteadyRingVortexLatticeMethodSolver`. Its constructor's `unsteady_problem` parameter and its `unsteady_problem` property are annotated with the shared parent problem type, so that the derived solvers can pass their own problem types through the constructor and narrow the property. `INTERNAL_TYPE_ALLOWLIST` in the public API test records both, and `docs/website/conf.py` holds a matching override for each, so the API reference shows `UnsteadyProblem`. Discuss a new exception before adding one.

The matching rules for docstrings are in the Private Names in Public Docstrings and Signatures section of [Type Hints and Docstrings](TYPE_HINT_AND_DOCSTRING_STYLE.md).

## Enforcement

### The `private-access` Hook

`scripts/check_private_access.py` is a pre-commit hook that parses the repository's source without importing it. It checks the access rule for code outside the package, and it checks the naming rules for modules, packages, module-level names, and the members of internal-only classes. It reads `__all__`, `_LAZY_MODULES`, and `_LAZY_CALLABLES` from `pterasoftware/__init__.py`.

The `private-access` GitHub action runs the same hook on every pull request and on every push to `main`.

The hook follows only names bound to the package or imported from it. It does not see an internal attribute read from an object, such as `solver._num_panels` in an example script, so review has to catch those.

### The Public API Test

`tests/unit/test_public_api.py` imports the package and compares it against four pins:

| Pin                       | What it records                                                                                                                       |
| ------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `PUBLIC_NAMES`            | A sorted copy of `__all__`                                                                                                            |
| `PUBLIC_MEMBERS`          | Each public class's public members, including the inherited ones                                                                      |
| `PUBLIC_PARAMETERS`       | Each public callable's parameter names in order, with a `"/"` after the positional-only ones and a `"*"` before the keyword-only ones |
| `INTERNAL_TYPE_ALLOWLIST` | The public annotations that are allowed to name an internal type                                                                      |

The pins are a deliberate second record. Any change to the public API fails the test until the matching pin is updated, so the change appears in review as an edit to the pins. The test also fails if a public member is a plain slot, if a public annotation names an internal type that is not on the allowlist, or if an allowlist entry no longer names one.

Deprecated members and parameters are left out of the pins. The test finds them with `find_deprecations` in `_deprecation.py`, the same source scan that keeps them out of the API reference. That scan only recognizes a deprecation written in the shape that the Deprecated API section of [Type Hints and Docstrings](TYPE_HINT_AND_DOCSTRING_STYLE.md) describes.

`tests/unit/test_package_init.py` separately checks that `__all__`, `_LAZY_CALLABLES`, and the `TYPE_CHECKING` imports agree.

### What Review Enforces

No tool checks who writes a backing slot or whether a member meets the criteria for being public. The write contracts rely on runtime guards (read-only properties, read-only ndarrays, tuples, and set once setters), unit tests, and review. The criteria rely on review alone.

## Changing the Public API

### Adding a Public Class or Function

1. Define it in an internal module.
2. Add its name to `__all__`, the `TYPE_CHECKING` block, and `_LAZY_CALLABLES` in `pterasoftware/__init__.py`.
3. Add its name to `PUBLIC_NAMES`. For a function, add its parameters to `PUBLIC_PARAMETERS`. For a class, add its members to `PUBLIC_MEMBERS`, and add the parameters of its constructor and of each public method to `PUBLIC_PARAMETERS`.
4. List its page in `docs/website/api.md`. The docs build writes one page for each name in `__all__` and warns about any page that `api.md` does not list, and the Read the Docs build fails on warnings.

### Adding a Public Member

1. Check it against the criteria in [Deciding Whether a Member Is Public](#deciding-whether-a-member-is-public).
2. Write it as a method or as a property with a docstring.
3. Add its name to `PUBLIC_MEMBERS` for every public class that has it. A member defined on an internal parent goes in the list of each public class that inherits it. For a method, add its parameters to `PUBLIC_PARAMETERS` under each of those classes too.

### Changing a Parameter

Update the callable's entry in `PUBLIC_PARAMETERS`. A new parameter is keyword-only.

### Removing, Renaming, or Hiding Something Public

Update the pins to match. If the old name stays as a deprecated alias, write the deprecation in the shape the source scan recognizes, so that the pins and the API reference leave the alias out. Whether a released name needs a deprecated alias is decided in review.

Adding, removing, or renaming a slot changes the save format, because serialization discovers each object's attributes from its `__slots__`. Giving a slot a leading underscore renames it. Bump `FORMAT_VERSION` in `_serialization.py` in the same pull request as any such change.
