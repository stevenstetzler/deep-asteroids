import click

from deep_asteroids.cli import main


@main.group()
@click.pass_context
def vet(ctx):
    """Label results `cleared` (passes the putative-real cut) or `vetted` (a human says it is real) (#51)."""


@vet.command()
@click.option("--run-id", required=True, help="A search definition's run_id")
@click.option("--result-num", "result_nums", multiple=True, required=True, type=int, help="Repeatable")
@click.option("--status", required=True, type=click.Choice(["cleared", "vetted"]))
@click.option("--vetter", default=None, help="Who looked (default: $USER)")
@click.option("--notes", default=None)
@click.pass_context
def mark(ctx, run_id, result_nums, status, vetter, notes):
    """Label the given results of one search. Appends to the history; the newest label wins."""
    import getpass

    from sqlalchemy.orm import Session

    from deep_asteroids.database import create_db
    from deep_asteroids.publish.vetting import result_ids_for, set_status

    with Session(create_db()) as session:
        try:
            ids = result_ids_for(session, run_id, result_nums)
        except LookupError as error:
            raise click.ClickException(str(error)) from error
        n = set_status(session, ids.values(), status, vetter=vetter or getpass.getuser(), notes=notes)
    click.echo(f"vet: labeled {n} result(s) {status}")


@vet.command()
@click.option("--night", "nights", multiple=True, type=int)
@click.option("--run-id", "run_ids", multiple=True, type=str)
@click.option("--sigma-v-threshold", type=float, default=0.00025, show_default=True,
              help="Putative-real cut threshold, same as `query results`")
@click.pass_context
def clear(ctx, nights, run_ids, sigma_v_threshold):
    """Label `cleared` every putative-real result of the selected searches that has no label yet.

    Never downgrades a `vetted` result. Needs `statistics`/`crossmatch` already run."""
    from sqlalchemy.orm import Session

    from deep_asteroids.cli.plot import classified, make_thresholds
    from deep_asteroids.database import create_db
    from deep_asteroids.publish.vetting import clear_putative_real

    if not (nights or run_ids):
        raise click.UsageError("select searches with --night and/or --run-id")
    thresholds = make_thresholds(2.0, 2.0, 2.0, sigma_v_threshold)
    with Session(create_db()) as session:
        rows = classified(session, nights, run_ids, thresholds)
        n, skipped = clear_putative_real(session, rows)
    click.echo(f"vet clear: {n} result(s) cleared, {skipped} already labeled")


@vet.command(name="list")
@click.option("--night", "nights", multiple=True, type=int)
@click.option("--run-id", "run_ids", multiple=True, type=str)
@click.option("--status", "statuses", multiple=True, type=click.Choice(["cleared", "vetted"]))
@click.pass_context
def list_(ctx, nights, run_ids, statuses):
    """Print `run_id|result_num|status|vetter|created_at` for each labeled result's newest label."""
    from find_asteroids.models import Result, Search
    from sqlalchemy import func, select
    from sqlalchemy.orm import Session

    from deep_asteroids.database import create_db
    from deep_asteroids.database.search import SearchDefinition
    from deep_asteroids.database.vetting import ResultVetting as V

    newest = select(func.max(V.id)).group_by(V.result_id)
    q = (select(Search.run_id, Result.result_num, V.status, V.vetter, V.created_at)
         .join(Result, Result.id == V.result_id).join(Search, Search.id == Result.search_id)
         .where(V.id.in_(newest)).order_by(Search.run_id, Result.result_num))
    if run_ids:
        q = q.where(Search.run_id.in_(run_ids))
    if nights:
        q = q.where(Search.run_id.in_(select(SearchDefinition.run_id).where(SearchDefinition.night.in_(nights))))
    if statuses:
        q = q.where(V.status.in_(statuses))
    with Session(create_db()) as session:
        for row in session.execute(q):
            click.echo("|".join("" if v is None else str(v) for v in row))


@main.group()
@click.pass_context
def publish(ctx):
    """Export results for submission to the MPC (#51)."""


@publish.command()
@click.option("--night", "nights", multiple=True, type=int)
@click.option("--run-id", "run_ids", multiple=True, type=str)
@click.option("--result-num", "result_nums", multiple=True, type=int, help="Only these result numbers (repeatable)")
@click.option("--any-status", is_flag=True,
              help="Ignore the vetting labels (examples/review only; the file fails validation until #46 anyway)")
@click.option("--output", required=True, type=click.Path(dir_okay=False), help="The ADES PSV file to write")
@click.option("--include-cleared", is_flag=True,
              help="Also export `cleared` (not yet human-vetted) results -- for review, never for submission")
@click.option("--n-points", type=click.IntRange(min=2), default=4, show_default=True)
@click.option("--omit-rms", is_flag=True,
              help="Drop the rmsRA/rmsDec columns (optional in the ADES schema). The file then VALIDATES, so "
                   "this is for checking the rest of the file only, until #46 provides uncertainties")
@click.option("--observer", "observers", multiple=True,
              help="Observer name for the header (repeatable); TODO: from the proposal. Omitted when none given")
@click.option("--submitter", default=None, help="Header submitter name (default: Steven Stetzler)")
@click.option("--measurer", default=None, help="Header measurer name (default: S. Stetzler)")
@click.pass_context
def ades(ctx, nights, run_ids, result_nums, any_status, output, include_cleared, n_points, omit_rms, observers,
         submitter, measurer):
    """Write the `vetted` results of the selected searches as an ADES PSV file, `--n-points` (4) per result.

    A result matching an MPChecker ephemeris gets that object's permID/provID; one matching an existing
    MPC tracklet is skipped (already submitted). Needs `crossmatch` already run.

    The points are the result's tracklet sampled from the start to the stop of its observing sequence
    (gathered points within 1" of the tracklet), equally spaced. rmsRA/rmsDec are written as NULL until
    #46, so the file cannot validate -- and so cannot be submitted -- yet. Also writes
    `<output>.map.csv`, mapping each `trkSub` back to its run_id/result_num."""
    from sqlalchemy import select
    from sqlalchemy.orm import Session

    from deep_asteroids.database import create_db
    from deep_asteroids.database.search import SearchDefinition
    from deep_asteroids.publish.ades import collect, write_files

    if not (nights or run_ids):
        raise click.UsageError("select searches with --night and/or --run-id")
    with Session(create_db()) as session:
        selected = set(run_ids)
        if nights:
            selected |= set(session.scalars(select(SearchDefinition.run_id).where(SearchDefinition.night.in_(nights))))
        summary = collect(session, sorted(selected), include_cleared=include_cleared, n=n_points,
                           result_nums=result_nums, any_status=any_status)
    header = {"omit_rms": omit_rms, "observers": observers}
    if submitter:
        header["submitter"] = submitter
    if measurer:
        header["measurer"] = measurer
    write_files(summary, output, **header)
    click.echo(summary.format())
