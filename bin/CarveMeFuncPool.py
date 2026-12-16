"""
SCIP-backed solver layer for CarveFungi.

This module preserves the public interface and downstream ``solution`` wrapper
used by CarveFungi's original CPLEX-backed CarveMeFuncPool.py, while replacing
the CPLEX-specific MILP construction and solution-pool access with PySCIPOpt.

The MILP formulation is kept equivalent to the original implementation:
  * one continuous flux variable per universal-model reaction;
  * steady-state mass-balance constraints;
  * minimum BIOMASS and ATP-maintenance fluxes;
  * forward/reverse binary reaction-selection variables;
  * big-M linkage between fluxes and selection variables;
  * optional exchange-uptake binary variables;
  * maximization of the supplied reaction scores.

SCIP stores feasible incumbent solutions found during optimization rather than
providing CPLEX's populate_solution_pool operation. Stored SCIP solutions are
therefore sorted, deduplicated by their binary selection pattern, filtered to
the requested relative objective window, and returned through the same
CarveFungi ``solution`` objects consumed by the downstream pruning stage.
"""

import math
import operator
import os
from statistics import mean

import cobra
from pyscipopt import Model, quicksum
from carvefungi_paths import biomass_id


class solution:
    """Compatibility wrapper expected by the downstream CarveFungi code."""

    obj = None
    sol = None

    def __init__(self, obj, sol):
        self.obj = obj
        self.sol = sol

    def get_variable_names(self):
        return self.sol.keys()

    def get_solution(self):
        return self.sol

    def get_obj(self):
        return self.obj


def _env_int(name, default, minimum=None):
    value = os.environ.get(name)
    if value is None or value == "":
        result = int(default)
    else:
        result = int(value)

    if minimum is not None and result < minimum:
        raise ValueError(f"{name} must be >= {minimum}; received {result}")

    return result


def _env_float(name, default=None, minimum=None):
    value = os.environ.get(name)

    if value is None or value == "":
        if default is None:
            return None
        result = float(default)
    else:
        result = float(value)

    if minimum is not None and result < minimum:
        raise ValueError(f"{name} must be >= {minimum}; received {result}")

    return result


def _finite_score(value, fallback):
    """Convert a reaction score to a finite float, using fallback if needed."""

    try:
        score = float(value)
    except (TypeError, ValueError):
        score = float(fallback)

    if not math.isfinite(score):
        score = float(fallback)

    return score


def generate_soln_pool(
    solver,
    all_variables,
    selection_variables,
    relgap=0.001,
    max_returned=5,
):
    """
    Optimize with SCIP and return CarveFungi-compatible solution objects.

    SCIP's solution storage is not identical to the CPLEX solution-pool
    population procedure. This function preserves the downstream interface by:

      1. solving the same MILP;
      2. retrieving all feasible solutions retained by SCIP;
      3. sorting them by objective value for a maximization problem;
      4. retaining solutions within ``relgap`` of the best stored objective;
      5. removing duplicate binary reaction-selection patterns;
      6. returning at most ``max_returned`` compatibility solutions.

    A single feasible solution is sufficient for the downstream CarveFungi
    pruning and SBML-writing stages.
    """

    print("\nStarting SCIP optimization...")
    solver.optimize()

    status = str(solver.getStatus())
    stored_solutions = list(solver.getSols())
    num_solutions = len(stored_solutions)

    print("SCIP status:", status)
    print("SCIP stored feasible solutions:", num_solutions)
    print("SCIP solving time (s):", round(float(solver.getSolvingTime()), 3))
    print("SCIP branch-and-bound nodes:", int(solver.getNNodes()))

    if num_solutions == 0:
        raise RuntimeError(
            "SCIP returned no feasible solutions. "
            f"Solver status: {status}. "
            "No reconstructed model can be passed to the pruning stage."
        )

    ranked = sorted(
        (
            (float(solver.getSolObjVal(scip_solution)), scip_solution)
            for scip_solution in stored_solutions
        ),
        key=lambda item: item[0],
        reverse=True,
    )

    best_objective = ranked[0][0]
    objective_tolerance = float(relgap) * max(1.0, abs(best_objective))
    minimum_accepted_objective = best_objective - objective_tolerance

    near_best = [
        (objective, scip_solution)
        for objective, scip_solution in ranked
        if objective >= minimum_accepted_objective
    ]

    print("Best SCIP objective:", best_objective)
    print("Near-best relative window:", relgap)
    print("Stored solutions inside window:", len(near_best))

    compatible_solutions = []
    seen_binary_patterns = set()

    for objective, scip_solution in near_best:
        binary_pattern = tuple(
            1 if solver.getSolVal(scip_solution, variable) >= 0.5 else 0
            for variable in selection_variables.values()
        )

        if binary_pattern in seen_binary_patterns:
            continue

        seen_binary_patterns.add(binary_pattern)

        values = {
            name: float(solver.getSolVal(scip_solution, variable))
            for name, variable in all_variables.items()
        }

        compatible_solutions.append(
            solution(
                objective,
                values,
            )
        )

        print(
            f"Accepted solution {len(compatible_solutions) - 1}: "
            f"objective={objective:.12g}"
        )

        if len(compatible_solutions) >= max_returned:
            break

    if not compatible_solutions:
        raise RuntimeError(
            "SCIP found feasible solutions, but none could be converted into "
            "a unique CarveFungi reaction-selection solution."
        )

    print(
        "Solutions passed to CarveFungi:",
        len(compatible_solutions),
    )
    print(
        "Average returned objective:",
        mean(item.get_obj() for item in compatible_solutions),
    )

    return compatible_solutions


def minmax_reduction(
    model,
    scores,
    min_growth=0.1,
    min_atpm=0.1,
    eps=1e-5,
    bigM=1e3,
    default_score=-1.0,
    uptake_score=1,
    ref_reactions=(),
    ref_score=0.0,
    feast=1e-6,
    opti=1e-5,
):
    """
    Apply the CarveFungi/CarveMe min-max reduction MILP using SCIP.

    The formulation is equivalent to the original CPLEX implementation, but
    uses PySCIPOpt for variable creation, linear constraints, optimization,
    and solution extraction.

    Args:
        model (cobra.Model): universal COBRA model.
        scores (dict-like): reaction scores.
        min_growth (float): minimum BIOMASS flux.
        min_atpm (float): minimum ATP-maintenance flux.
        eps (float): minimum nonzero flux linked to an active direction.
        bigM (float): big-M flux bound used by the binary linkage constraints.
        default_score (float): score assigned to unannotated internal reactions.
        uptake_score (float): score assigned to exchange uptake binaries.
        ref_reactions (iterable): reference reactions receiving ``ref_score``
            when they do not already have an explicit score.
        ref_score (float): fallback score for reference reactions.
        feast (float): SCIP primal feasibility tolerance.
        opti (float): SCIP relative MIP-gap stopping tolerance.

    Environment variables:
        CARVEFUNGI_SCIP_MAX_STORED_SOLUTIONS
            Maximum number of feasible solutions retained by SCIP. Default 100.

        CARVEFUNGI_SCIP_RETURN_SOLUTIONS
            Maximum number of near-best, distinct solutions passed downstream.
            Default 5.

        CARVEFUNGI_SCIP_POOL_RELGAP
            Relative objective window used when selecting stored solutions.
            Default 0.001, matching the former CPLEX pool relative gap.

        CARVEFUNGI_SCIP_TIME_LIMIT
            Optional wall-clock time limit in seconds. Unset means unlimited.

        CARVEFUNGI_SCIP_MEMORY_MB
            Optional SCIP memory limit in MB. Unset means SCIP's default.

        CARVEFUNGI_SCIP_VERBOSITY
            SCIP display verbosity from 0 to 5. Default 4.

        CARVEFUNGI_SCIP_WRITE_PROBLEM
            Optional output path for writing the generated SCIP problem.
    """

    try:
        _bm = biomass_id(model.reactions)
    except KeyError:
        _bm = None
    if _bm is None:
        raise KeyError(
            "The universal model does not contain a biomass reaction (BIOMASS_C or BIOMASS)."
        )

    if "UF01847_CE" not in model.reactions:
        raise KeyError(
            "The universal model does not contain the required ATP-maintenance "
            "reaction UF01847_CE."
        )

    problem = Model("CarveFungi_minmax_reduction")

    max_stored_solutions = _env_int(
        "CARVEFUNGI_SCIP_MAX_STORED_SOLUTIONS",
        100,
        minimum=1,
    )
    max_returned_solutions = _env_int(
        "CARVEFUNGI_SCIP_RETURN_SOLUTIONS",
        5,
        minimum=1,
    )
    pool_relgap = _env_float(
        "CARVEFUNGI_SCIP_POOL_RELGAP",
        0.001,
        minimum=0.0,
    )
    time_limit = _env_float(
        "CARVEFUNGI_SCIP_TIME_LIMIT",
        default=None,
        minimum=0.0,
    )
    memory_limit = _env_float(
        "CARVEFUNGI_SCIP_MEMORY_MB",
        default=None,
        minimum=0.0,
    )
    verbosity = _env_int(
        "CARVEFUNGI_SCIP_VERBOSITY",
        4,
        minimum=0,
    )

    # Numerical and stopping tolerances.
    problem.setParam("numerics/feastol", float(feast))
    problem.setParam("limits/gap", max(0.0, float(opti)))

    # SCIP's feasible-solution storage.
    problem.setParam("limits/maxsol", max_stored_solutions)
    problem.setParam("limits/maxorigsol", max_stored_solutions)

    # Solver display and optional resource limits.
    problem.setParam("display/verblevel", min(5, verbosity))

    if time_limit is not None:
        problem.setParam("limits/time", time_limit)

    if memory_limit is not None:
        problem.setParam("limits/memory", memory_limit)

    reactions = list(model.reactions)
    internal_reactions = [
        reaction
        for reaction in reactions
        if not reaction.id.endswith("_E")
    ]
    exchange_reactions = [
        reaction
        for reaction in reactions
        if reaction.id.endswith("_E")
    ]

    all_variables = {}
    flux_variables = {}

    # One continuous flux variable per universal-model reaction.
    for reaction in reactions:
        variable = problem.addVar(
            name=reaction.id,
            vtype="C",
            lb=float(reaction.lower_bound),
            ub=float(reaction.upper_bound),
        )
        flux_variables[reaction.id] = variable
        all_variables[reaction.id] = variable

    constraint_count = 0

    # Steady-state mass-balance constraints: S * v = 0.
    for metabolite in model.metabolites:
        terms = [
            float(reaction.metabolites[metabolite])
            * flux_variables[reaction.id]
            for reaction in metabolite.reactions
        ]

        if not terms:
            continue

        problem.addCons(
            quicksum(terms) == 0.0,
            name=f"mass_balance_{metabolite.id}",
        )
        constraint_count += 1

    score_source = scores.copy()
    reference_set = set(ref_reactions or ())

    # Build a complete, finite score map for all internal reactions.
    reaction_scores = {}
    fallback_count = 0

    for reaction in internal_reactions:
        reaction_id = reaction.id

        if reaction_id in reference_set and ref_score != 0:
            fallback = float(ref_score)
        elif reaction_id == "UF01847_CE":
            fallback = 0.0
        else:
            fallback = float(default_score)

        if hasattr(score_source, "get"):
            raw_score = score_source.get(reaction_id, fallback)
        else:
            try:
                raw_score = score_source[reaction_id]
            except (KeyError, TypeError, IndexError):
                raw_score = fallback

        score = _finite_score(raw_score, fallback)
        reaction_scores[reaction_id] = score

        try:
            was_missing = reaction_id not in score_source
        except TypeError:
            was_missing = raw_score == fallback

        if was_missing:
            fallback_count += 1

    if fallback_count:
        print(
            "Internal reactions using fallback/default scores:",
            fallback_count,
        )

    # Minimum biomass production and ATP maintenance.
    problem.addCons(
        flux_variables[biomass_id(model.reactions)] >= float(min_growth),
        name="min_growth",
    )
    constraint_count += 1

    problem.addCons(
        flux_variables["UF01847_CE"] >= float(min_atpm),
        name="min_atpm",
    )
    constraint_count += 1

    forward_variables = {}
    reverse_variables = {}
    exchange_selection_variables = {}
    selection_variables = {}
    objective_terms = []

    # Direction-selection binaries for all internal reactions.
    for reaction in internal_reactions:
        reaction_id = reaction.id
        score = reaction_scores[reaction_id]

        if reaction.lower_bound < 0:
            variable_name = "yr_" + reaction_id
            variable = problem.addVar(
                name=variable_name,
                vtype="B",
                lb=0.0,
                ub=1.0,
            )
            reverse_variables[reaction_id] = variable
            selection_variables[variable_name] = variable
            all_variables[variable_name] = variable
            objective_terms.append(score * variable)

        if reaction.upper_bound > 0:
            variable_name = "yf_" + reaction_id
            variable = problem.addVar(
                name=variable_name,
                vtype="B",
                lb=0.0,
                ub=1.0,
            )
            forward_variables[reaction_id] = variable
            selection_variables[variable_name] = variable
            all_variables[variable_name] = variable
            objective_terms.append(score * variable)

    # Exchange-uptake binaries, preserving the original CarveFungi objective.
    if uptake_score != 0:
        for reaction in exchange_reactions:
            variable_name = "y_" + reaction.id
            variable = problem.addVar(
                name=variable_name,
                vtype="B",
                lb=0.0,
                ub=1.0,
            )
            exchange_selection_variables[reaction.id] = variable
            selection_variables[variable_name] = variable
            all_variables[variable_name] = variable
            objective_terms.append(float(uptake_score) * variable)

    # Link internal reaction fluxes to their forward/reverse binaries.
    for reaction in internal_reactions:
        reaction_id = reaction.id
        flux = flux_variables[reaction_id]
        forward = forward_variables.get(reaction_id)
        reverse = reverse_variables.get(reaction_id)

        if reverse is not None and forward is not None:
            problem.addCons(
                flux - float(eps) * forward + float(bigM) * reverse >= 0.0,
                name="lb_" + reaction_id,
            )
            constraint_count += 1

            problem.addCons(
                flux - float(bigM) * forward + float(eps) * reverse <= 0.0,
                name="ub_" + reaction_id,
            )
            constraint_count += 1

            problem.addCons(
                forward + reverse <= 1.0,
                name="rev_" + reaction_id,
            )
            constraint_count += 1

        elif forward is not None:
            problem.addCons(
                flux - float(eps) * forward >= 0.0,
                name="lb_" + reaction_id,
            )
            constraint_count += 1

            problem.addCons(
                flux - float(bigM) * forward <= 0.0,
                name="ub_" + reaction_id,
            )
            constraint_count += 1

        elif reverse is not None:
            problem.addCons(
                flux + float(bigM) * reverse >= 0.0,
                name="lb_" + reaction_id,
            )
            constraint_count += 1

            problem.addCons(
                flux + float(eps) * reverse <= 0.0,
                name="ub_" + reaction_id,
            )
            constraint_count += 1

    # Link exchange uptake to exchange-selection binaries.
    if uptake_score != 0:
        for reaction in exchange_reactions:
            problem.addCons(
                flux_variables[reaction.id]
                + float(bigM) * exchange_selection_variables[reaction.id]
                >= 0.0,
                name="lb_" + reaction.id,
            )
            constraint_count += 1

    problem.setObjective(
        quicksum(objective_terms),
        sense="maximize",
    )

    continuous_count = len(flux_variables)
    binary_count = len(selection_variables)
    total_variable_count = len(all_variables)

    print("\n===== SCIP MILP SIZE =====")
    print("Continuous variables:", continuous_count)
    print("Binary variables:", binary_count)
    print("Total variables:", total_variable_count)
    print("Constraints:", constraint_count)
    print("Internal reactions:", len(internal_reactions))
    print("Exchange reactions:", len(exchange_reactions))
    print("==========================\n")

    # Guard against accidental formulation drift for this solver backend.
    if total_variable_count != continuous_count + binary_count:
        raise RuntimeError(
            "SCIP variable accounting is inconsistent before optimization."
        )

    problem_path = os.environ.get("CARVEFUNGI_SCIP_WRITE_PROBLEM")

    if problem_path:
        problem.writeProblem(problem_path)
        print("SCIP problem written to:", problem_path)

    return generate_soln_pool(
        problem,
        all_variables=all_variables,
        selection_variables=selection_variables,
        relgap=pool_relgap,
        max_returned=max_returned_solutions,
    )


def carve_model(
    model,
    reaction_scores,
    min_growth=0.1,
    min_atpm=0.1,
    default_score=-0.1,
    uptake_score=1.0,
    eps=1e-5,
    feast=1e-6,
    opti=1e-6,
):
    """
    Reconstruct a metabolic model using the SCIP-backed CarveFungi MILP.

    The return structure is unchanged from the original implementation:
    ``(objective_values, reconstructed_models)``.
    """

    scores = reaction_scores

    if default_score is None:
        default_score = -1.0

    if uptake_score is None:
        uptake_score = 0.0

    reconstructed_model = model.copy()

    solutions = minmax_reduction(
        reconstructed_model,
        scores,
        eps=eps,
        default_score=default_score,
        uptake_score=uptake_score,
        min_growth=min_growth,
        min_atpm=min_atpm,
        feast=feast,
        opti=opti,
    )

    solutions = select_best_models(solutions)

    if not solutions:
        raise RuntimeError(
            "The SCIP optimization returned no model-selection solutions."
        )

    models = []
    objective = []

    for index, (sol, obj) in enumerate(solutions.items()):
        reconstructed_model = model.copy()
        print("Solution " + str(index))

        inactive = inactive_reactions(
            reconstructed_model,
            sol,
        )

        reconstructed_model.remove_reactions(inactive)
        reconstructed_model, removed = (
            cobra.manipulation.delete.prune_unused_metabolites(
                reconstructed_model
            )
        )
        reconstructed_model.objective = biomass_id(reconstructed_model.reactions)

        print(reconstructed_model.optimize())

        models.append(reconstructed_model)
        objective.append(obj)

    return objective, models


def select_best_models(solutions):
    """Return at most the five highest-objective compatibility solutions."""

    best_candidates = {
        sol: sol.get_obj()
        for sol in solutions
    }

    return dict(
        sorted(
            best_candidates.items(),
            key=operator.itemgetter(1),
            reverse=True,
        )[:5]
    )


def inactive_reactions(model, solution):
    """
    Identify reactions to remove using the original CarveFungi binary logic.
    """

    inactive = []

    internal = [
        reaction.id
        for reaction in model.reactions
        if not reaction.id.endswith("_E")
    ]
    external = [
        reaction.id
        for reaction in model.reactions
        if reaction.id.endswith("_E")
    ]

    solution_values = solution.get_solution()
    threshold = 0.5

    for reaction_id in internal:
        forward_name = "yf_" + reaction_id
        reverse_name = "yr_" + reaction_id

        has_forward = forward_name in solution_values
        has_reverse = reverse_name in solution_values

        if (
            has_forward
            and has_reverse
            and solution_values[forward_name] < threshold
            and solution_values[reverse_name] < threshold
        ):
            inactive.append(reaction_id)

        elif (
            not has_forward
            and has_reverse
            and solution_values[reverse_name] < threshold
        ):
            inactive.append(reaction_id)

        elif (
            has_forward
            and not has_reverse
            and solution_values[forward_name] < threshold
        ):
            inactive.append(reaction_id)

    inactive_external = []

    for reaction_id in external:
        try:
            neighbors = []

            for metabolite in model.reactions.get_by_id(
                reaction_id
            ).metabolites:
                for reaction in metabolite.reactions:
                    neighbors.append(reaction.id)

            if len(set(neighbors) - set(inactive)) == 1:
                inactive_external.append(reaction_id)

        except Exception as exc:
            raise RuntimeError(
                "Failed while checking external reaction "
                f"{reaction_id}: {exc}"
            ) from exc

    return inactive + inactive_external
