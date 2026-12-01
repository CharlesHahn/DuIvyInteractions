# -*- coding: utf-8 -*-
"""run 预填与 run again UI：prefill_note、预填表单、job/type 的 run_again_url。

模板级渲染（TEMPLATES.env + 契约上下文），不依赖服务端 ?h5=/job 端点是否已落地。
"""

from types import SimpleNamespace

from DuIvyInteractions.web import app as web_app
from DuIvyInteractions.web.app import (FORCE_FIELDS, INTERACTIONS, PAIRINGS,
                                       STRATEGIES, _run_form_defaults)


def _run_context(**overrides):
    form = _run_form_defaults()
    form.update({"topology": "/t/md.tpr", "trajectory": "/t/md.xtc",
                 "output": "/out"})
    context = {"title": "new calculation", "browse_mode": "picker",
               "root": "/tmp", "ffs": list(FORCE_FIELDS),
               "strategies": list(STRATEGIES), "pairings": list(PAIRINGS),
               "interactions": list(INTERACTIONS), "form": form,
               "error": "", "recent_jobs": [], "prefill_note": ""}
    context.update(overrides)
    return context


def _render_run(**overrides):
    template = web_app.TEMPLATES.env.get_template("run.html")
    return template.render(_run_context(**overrides))


def _job_view():
    return SimpleNamespace(id="abc123", summary="amber · two_pass",
                           status="done", elapsed=1.5,
                           params_preview="dii run --ff amber",
                           lines_total=1, lines=["done"], output_dir="/out",
                           h5_files=["hydrogen_bond.h5"], error="")


def _render_job(**overrides):
    context = {"title": "job", "browse_mode": "picker", "root": "/tmp",
               "job": _job_view(), "recent_jobs": []}
    context.update(overrides)
    return web_app.TEMPLATES.env.get_template("job.html").render(context)


def test_prefill_note_rendered_when_present():
    html = _render_run(prefill_note="prefilled from job abc123")
    assert 'class="hint"' in html
    assert "prefilled from job abc123" in html


def test_prefill_note_absent_when_empty():
    html = _render_run()
    assert 'class="run-form"' in html
    assert "prefilled from" not in html


def test_prefilled_form_values_are_rendered():
    html = _render_run(prefill_note="from h5")
    assert 'value="/t/md.tpr"' in html
    assert 'value="/t/md.xtc"' in html
    assert 'value="/out"' in html


def test_job_page_offers_reuse_parameters_outside_job_done():
    html = _render_job(run_again_url="/run?job=abc123")
    assert 'href="/run?job=abc123"' in html
    assert "reuse parameters" in html
    result_at = html.index('id="jobResult"')
    link_at = html.index("reuse parameters")
    done_at = html.index('id="jobDone"')
    assert result_at < link_at < done_at


def test_job_reuse_link_available_for_failed_and_cancelled_states():
    for status in ("failed", "cancelled"):
        job = _job_view()
        job.status = status
        job.error = "boom" if status == "failed" else ""
        html = _render_job(job=job, run_again_url="/run?job=abc123")
        assert "reuse parameters" in html
        assert html.index("reuse parameters") < html.index('id="jobDone"')


def test_job_page_omits_reuse_without_url():
    html = _render_job(run_again_url="")
    assert "reuse parameters" not in html
