"""Observe this run's output, processes, and queue. Workflow and child processes control computation, scheduling, and completion."""
from __future__ import annotations

from collections import Counter, deque
from contextlib import nullcontext
from dataclasses import dataclass, field
from datetime import datetime
import html
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import threading

_LOADED_MODULE_CODE = sys._getframe().f_code

import time
from typing import TextIO


ANSI = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")
CHILD_ENV = "DNA_PIPELINE_PRESENTATION_CHILD"
SNAKEMAKE_JOB_ID = r"(?:[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}|\d+)"


def observe_slurm_group_completion(workflow) -> None:
    """Record a completed Slurm group's UUID alongside the plugin's group submission log."""
    if getattr(getattr(workflow, 'executor_plugin', None), 'cli_prefix', None) != 'slurm':
        return
    executor = getattr(workflow.scheduler, '_executor', None)
    completed = getattr(executor, 'handle_job_success', None)
    if completed is None:
        return

    def report(job):
        result = completed(job)
        try:
            if job.is_group():
                print(f'[Alopex group finished] {job.jobid}', flush=True)
        except Exception:
            pass  # The scheduler's result is authoritative even when a display event is absent.
        return result

    executor.handle_job_success = report


def duration(seconds: float) -> str:
    seconds = max(0, int(seconds))
    return f"{seconds // 3600:02d}:{seconds // 60 % 60:02d}:{seconds % 60:02d}"


class LogCursor:
    """Read new lines and carriage-return progress updates with bounded reads and partial-line storage."""

    def __init__(self, path: Path):
        self.path = path
        self.offset = 0
        self.identity = None
        self.pending = b""
        self.read_failed = False

    def read(self, final: bool = False) -> list[str]:
        try:
            with self.path.open("rb") as handle:
                st = os.fstat(handle.fileno())
                identity = (st.st_dev, st.st_ino)
                if identity != self.identity or st.st_size < self.offset:
                    self.offset, self.pending = 0, b""
                self.identity = identity
                handle.seek(self.offset)
                chunk = handle.read(256 * 1024)
                self.offset = handle.tell()
                at_end = self.offset == st.st_size
                self.read_failed = False
        except OSError:
            self.read_failed = True
            return []
        fragments = re.split(rb"[\r\n]", self.pending + chunk)
        self.pending = fragments.pop()[-65536:]
        if final and at_end and self.pending:
            fragments.append(self.pending)
            self.pending = b""
        return [ANSI.sub("", value.decode("utf-8", "replace")) for value in fragments if value]


@dataclass
class RunView:
    mode: str
    title: str
    log_path: Path
    project: Path | None = None
    budget: int | None = None
    started: float = field(default_factory=time.monotonic)
    start_text: str = field(default_factory=lambda: datetime.now().astimezone().isoformat(timespec="seconds"))
    status: str = "Running"
    phase: str = "Startup and preparation"
    stage: int = 0
    total: int = 0
    phase_started: float = field(default_factory=time.monotonic)
    progress: str = ""
    metadata: str = ""
    result_log: Path | None = None
    detail_log: Path | None = None
    summary_log: Path | None = None
    detail: deque = field(default_factory=lambda: deque(maxlen=100))
    sampling: deque = field(default_factory=lambda: deque(maxlen=100))
    diagnostics: deque = field(default_factory=lambda: deque(maxlen=40))
    warnings: Counter = field(default_factory=Counter)
    phases: dict = field(default_factory=dict)
    routes: dict = field(default_factory=dict)
    jobs: dict = field(default_factory=dict)
    queue_rows: list = field(default_factory=list)
    queue_note: str = ""
    queue_available: bool = False
    resources: dict = field(default_factory=dict)
    failure: str = ""
    cleanup: str = ""
    repaired: bool = False
    worker_success: bool = False
    cells: str = ""
    caches: dict = field(default_factory=dict)
    pending_rule: str = ""
    pending_job: str = ""
    job_context: dict = field(default_factory=dict)
    facts: dict = field(default_factory=dict)
    awaiting_controller_path: bool = False
    awaiting_summary_path: bool = False

    def consume(self, line: str) -> bool:
        """Parse known text and explicit display events. Retain unrecognized native output in the complete log."""
        line = line.strip()
        if not line:
            return False
        self.diagnostics.append(line[-1200:])
        message = re.sub(r"^\[[^]]+\]\s+(?:INFO|DEBUG|WARNING|ERROR)\s+", "", line)
        significant = False
        # Keep recognizing progress markers from logs produced by earlier releases.
        for key, markers in (
            ('platform', ('Platform:', '平台：')),
            ('allocation', ('Detected an active Slurm job', '检测到当前 Slurm 作业')),
            ('submission', ('SLURM job:',)),
            ('queue_end', ('state=COMPLETED exit=0:0',)),
            ('download', ('download missing Rust dependencies', '下载缺失的 Rust 依赖')),
        ):
            if any(marker in message for marker in markers):
                self.facts[key] = message
                significant = True
        submitted = re.match(r'SLURM job:\s*(\d+)', message)
        if submitted:
            self.jobs[submitted[1]] = 'Build'
        if self.mode.startswith('doctor-') and message.startswith((
            'Creating or updating ', 'Reusing unchanged ', 'Building in a temporary directory',
            'Assembling in a temporary directory', 'Build plan:', 'Downloading ', 'Compiling ',
            'Control smoke test', 'Creating the remaining Conda environments',
            'Remaining Conda environments passed',
            '创建/更新 ', '复用未变化的 ', '在临时目录构建', '在临时目录组装', '构建计划：',
            '下载', '编译', 'control smoke test', '其它 Conda 环境创建',
        )):
            self.phase = message.split('：',1)[0].split(':',1)[0][:100]
            self.phase_started = time.monotonic()
            self.detail.append(message)
            significant = True
        match = re.search(
            r"(?:^Stage |阶段 )(\d+)/(\d+)(?:: |：)(.*)|^Step (\d+)/(\d+) START: (.*)", message,
        )
        if match:
            a, b, text = match.groups()[:3] if match[1] else match.groups()[3:]
            self.stage, self.total, self.phase = int(a), int(b), text
            self.phase_started = time.monotonic()
            self.phases[self.stage] = [self.phase, "Running", "—"]
            significant = True
        done = re.search(
            r"(?:^Stage complete\. Elapsed: |阶段完成；耗时：)(\d+(?:\.\d+)?)s"
            r"|^Step \d+/\d+ OK: .*?\((\d+)s", message,
        )
        if done and self.stage in self.phases:
            self.phases[self.stage][1:] = ["Complete", duration(float(done[1] or done[2]))]
            significant = True
        if message.startswith("提交 QC 表"):
            self.phase, self.phase_started = "Final commit and closing file handles", time.monotonic()
            significant = True
        if message.startswith("QC complete.") or "QC 已完成；" in message:
            self.worker_success = True  # Wait for the child to exit, including handle cleanup in finally.
        if message.startswith(("QC input:", "QC 输入：")):
            self.cells = message
        if message.startswith(("Reused current complete QC", "已复用当前完整 QC")):
            self.caches["CpG"] = "Reused"
        if "Decode once, summarize" in message or "单次解码，汇总" in message:
            self.caches["CpG"] = "Computed"
        if "Reused validated cached CpG results" in message or "复用已核验缓存" in message:
            self.caches['CpG'] = 'Reused'
        elif '正在从 CpG 表流式提取统计信息' in message:
            self.caches['CpG'] = 'Computed'
        for name in ('Gini', 'TSS'):
            if f'命中 {name}' in message:
                self.caches[name] = 'Reused'
            elif f'开始计算 {name}' in message:
                self.caches[name] = 'Computed'
        if '本次跳过 TSS' in message:
            self.caches['TSS'] = 'Skipped'
        if "Protocol:" in message:
            self.metadata = message
            significant = True
        if message.startswith("Cores:"):
            try:
                self.budget = int(message.partition(":")[2])
            except ValueError:
                pass
        if "SLURM jobs:" in message or "Mem budget:" in message:
            self.detail.append(message)
            significant = True
        rule = re.match(r'(?:local)?rule ([\w.-]+):', message)
        if rule:
            self.pending_rule, self.pending_job = rule[1], ''
            if self.mode == 'pipeline' and self.phase == 'Startup and preparation':
                self.phase = 'Workflow scheduling and execution'
                self.phase_started = time.monotonic()
        local_job = re.match(r'jobid: (\d+)', message)
        if local_job:
            self.pending_job = local_job[1]
            self.job_context[self.pending_job] = [self.pending_rule, '—']
        sample = re.search(r'wildcards:.*?(?:cell|sample|run)=([^, ]+)', message)
        if sample and self.pending_job:
            self.job_context[self.pending_job][1] = sample[1]
        if message.startswith("Controller log:"):
            self.awaiting_controller_path = True
        if self.awaiting_controller_path and self.project is not None:
            # The project root comes from argv and can contain newlines. Only the controller filename is guaranteed ASCII.
            name = re.search(r'(?:^|/)([A-Za-z0-9_.-]+\.log)$',message)
            if name:
                self.result_log = self.project/'04_logs/controller'/name[1]
                self.awaiting_controller_path = False
        if message.startswith("Detail log :"):
            self.detail_log = Path(message.partition(":")[2].strip())
        if message.startswith("Summary log:"):
            self.awaiting_summary_path = True
        if self.awaiting_summary_path:
            name = re.search(r'(?:^|/)(doctor\.[A-Za-z0-9_.-]+\.summary\.log)$',message)
            if name:
                self.summary_log = self.log_path.parent/name[1]
                self.detail_log = self.log_path.parent/name[1].replace('.summary.log','.detail.log')
                self.awaiting_summary_path = False
        route = re.match(r"\[Alopex route\] (\S+) (running|passed|failed|verified)(?: (.*))?$", message)
        if route:
            name, state, note = route.groups()
            old = self.routes.get(name, {})
            self.routes[name] = {"state": state, "started": old.get("started", time.monotonic()), "note": note or ""}
            significant = True
        if "[REPAIR]" in message:
            self.repaired = True
        if message.startswith(("Temporary sandbox:", "临时沙箱：")):
            self.cleanup = re.split(r"[:：]", message, maxsplit=1)[1].strip()
        native_progress = re.match(r"(\d+) of (\d+) steps \((\d+)%\)", message)
        if native_progress:
            self.progress = f"{native_progress[1]}/{native_progress[2]} workflow tasks complete"
            significant = True
        job = re.search(rf"Job ({SNAKEMAKE_JOB_ID}) has been submitted with SLURM jobid (\d+(?:_\d+)?)", message)
        if job:
            self.jobs[job[2]] = job[1]
        # Use the external_jobid for each array element emitted by the Slurm plugin. Poll only this run's jobs.
        array_job = re.search(rf"external_jobid=(\d+_\d+),\s*snakemake_jobid=({SNAKEMAKE_JOB_ID})(?=\W|$)", message)
        if array_job:
            self.jobs[array_job[1]] = array_job[2]
        finished_job = re.match(rf"(?:Finished jobid:|\[Alopex group finished\]) ({SNAKEMAKE_JOB_ID})(?=\s|$)", message)
        if finished_job:
            task = finished_job[1]
            self.job_context.pop(task, None)
            if self.pending_job == task:
                self.pending_job = ''
            # Use the controller's completion event. Keep jobs missing from squeue for subsequent checks.
            self.jobs = {job: local for job, local in self.jobs.items() if local != task}
            self.queue_rows = [row for row in self.queue_rows if row['id'] in self.jobs]
        doctor_job = re.match(r"\[Alopex job\] (\d+) (.*)", message)
        if doctor_job:
            self.jobs[doctor_job[1]] = doctor_job[2]
        if "TSS 按 CloneID" in message or message.startswith("CloneID="):
            self.sampling.append(message)
        elif any(word in message for word in (
            "SingleCpG", "Reused validated cached CpG results", "缓存", "开始计算", "跳过 TSS",
        )):
            self.detail.append(message)
        if "WARNING" in line or message.startswith("WARNING:"):
            if message in self.warnings or len(self.warnings) < 100:
                self.warnings[message] += 1
            significant = True
        if re.search(r"\b(?:ERROR|Error|Exception|FAIL)\b|(?:Error|Exception):", line) or "[FAIL]" in line:
            self.failure = message[-1200:]
            significant = True
        return significant

    def finish(self, code: int, interrupted: bool = False) -> None:
        self.status = "Interrupted" if interrupted else ("READY" if self.mode == "doctor" else "Complete") if code == 0 else "Failed"
        if code:
            self.failure = self.failure or f"Child process exited with code {code}. See the full log for context."
        if self.stage in self.phases and code:
            self.phases[self.stage][1] = self.status

    def lines(self) -> list[str]:
        elapsed = duration(time.monotonic() - self.started)
        finished = self.status != "Running"
        rows = [f"{self.title}  ·  {self.status}", f"Started  {self.start_text}"]
        if self.project:
            rows.append(f"Project  {self.project.name}")
        if not finished:
            phase = f"{self.stage}/{self.total} · " if self.total else ""
            rows += [f"Current stage  {phase}{self.phase}", f"Elapsed  {elapsed} total · {duration(time.monotonic() - self.phase_started)} in this stage"]
        else:
            rows += [f"Total elapsed  {elapsed}"]
            if self.resources.get('peak') is not None:
                label={'root_only':'Main-process RSS', 'partial_tree':'Readable-process RSS total'}.get(self.resources.get('scope'), 'Process-tree RSS total')
                rows.append(f"Resources  Peak sampled {label}: {self.resources['peak']/2**30:.2f} GiB")
        if self.metadata:
            rows.append(self.metadata)
        rows.extend(self.facts.values())
        if self.cells:
            rows.append(self.cells)
        if self.caches:
            rows.append('Cache  ' + ' · '.join(f'{name} {state}' for name,state in self.caches.items()))
        if self.progress:
            rows.append("Progress  " + self.progress + " · time remaining unavailable")
        if self.mode.startswith("doctor"):
            for name, item in list(self.routes.items())[:3]:
                label = {"running": "Running", "passed": "Run complete, verification pending", "failed": "Failed", "verified": "Verified"}[item['state']]
                rows.append(f"Route  {name} · {label} {item['note']}")
            if finished and self.status == "READY":
                rows.append(f"Checks  {self.stage}/{self.total} stages passed" if self.total else "Checks complete")
                rows.append("Repair  " + ("Repaired and verified" if self.repaired else "No repair needed"))
            if self.cleanup:
                rows.append("Cleanup  " + self.cleanup)
        if not finished:
            r = self.resources
            cpu = f"{r['cpu']:.1f} cores" if r.get('cpu') is not None else "Awaiting sample or unavailable"
            budget = f" / {self.budget} core budget" if self.budget else ""
            rows.append(f"Local  CPU {cpu}{budget}")
            if r.get('scope') == 'root_only':
                rows.append('Sampling scope  Main process only. Process-tree enumeration unavailable.')
            elif r.get('scope') == 'partial_tree':
                rows.append('Sampling scope  Some processes are unreadable. CPU and RSS totals cover readable processes only.')
            if r.get('rss') is not None:
                label={'root_only':'Main-process RSS', 'partial_tree':'Readable-process RSS total'}.get(r.get('scope'), 'Process-tree RSS total')
                rows.append(f"Memory  {label} {r['rss']/2**30:.2f} GiB · sampled peak {r['peak']/2**30:.2f} GiB")
            else:
                rows.append("Memory  Process RSS total unavailable")
            count=r.get('children') if r.get('children') is not None else 'Unavailable'
            rows.append(f"Processes  Main PID {r.get('pid', '—')} · children {count} · active: {r.get('active', '—')}")
            if self.jobs:
                running = [j for j in self.queue_rows if j['state'] in {'RUNNING', 'COMPLETING'}]
                pending = [j for j in self.queue_rows if j['state'] == 'PENDING']
                counts = f'{len(running)} running · {len(pending)} queued' if self.queue_available else 'Job counts unavailable'
                rows.append(f"Slurm  {counts} · {self.queue_note or 'Waiting for a queue sample'}")
                if self.queue_available:
                    memory = f"{sum(j['memory_mib'] for j in running)/1024:.1f} GiB" if all(j['memory_mib'] is not None for j in running) else 'Memory unavailable'
                    rows.append(f"Requested by running jobs  {sum(j['cpus'] for j in running)} CPU cores / {memory}")
                rows.append("Remote measurements  CPU and RSS unavailable")
                for item in self.queue_rows[:3]:
                    context = self.job_context.get(self.jobs.get(item['id']), ['Stage unavailable', 'Sample unavailable'])
                    rows.append(f"Job {item['id']} · {' / '.join(context)} · {item['state']} · {item['runtime']} · {item['node']} · {item['reason']}")
        for warning, count in list(self.warnings.items())[:3]:
            rows.append(f"Warning  {warning}" + (f" ({count} occurrences)" if count > 1 else ""))
        if self.failure and self.status in {"Failed", "Interrupted"}:
            rows += [f"Cause  {self.failure}", "Next step  Open the full log and check the first error and its inputs."]
        if finished and self.status == "Complete" and self.project:
            if self.mode == "qc":
                rows.append(f"Output  {self.project}/06_downstream/DNAme_QC_Information.csv")
            else:
                rows += [f"Results  {self.project}/03_results/", f"Report  {self.project}/03_results/QC_Results/multiqc_report.html"]
        rows.append(f"Log  {self.detail_log or self.result_log or self.log_path}")
        # Escape control characters for display while preserving the raw log and the bytes in paths passed to the OS.
        return [json.dumps(row,ensure_ascii=False) if any(ord(c)<32 or ord(c)==127 for c in row) else row for row in rows]


class ProcessSampler:
    """Sample active processes. Aggregate RSS includes shared pages and is unsuitable for budgets or exact peaks."""

    def __init__(self, pid: int):
        self.pid, self.previous = pid, {}
        self.last_sample = 0.0
        self.root_created = None
        self.peaks = {'tree': 0, 'root_only': 0, 'partial_tree': 0}

    def sample(self, now: float) -> dict:
        try:
            import psutil
            root = psutil.Process(self.pid)
            created = root.create_time()
            if self.root_created is not None and created != self.root_created:
                return dict(pid=self.pid, cpu=None, rss=None, active="Original process exited")
            self.root_created = created
            try:
                children = root.children(recursive=True)
                tree_available = True
            except (psutil.Error, OSError):
                children, tree_available = [], False
            # Include the subprocess tree started by the current display process in monitoring.
            excluded = {os.getpid()}
            found, current, usage, known, rss, active = [], {}, 0.0, 0, 0, []
            incomplete = False
            for proc in [root, *children]:
                if proc.pid in excluded:
                    continue
                try:
                    with proc.oneshot():
                        identity = (proc.pid, proc.create_time())
                        times = proc.cpu_times()
                        cpu_time = times.user + times.system
                        memory = proc.memory_info().rss
                        name = proc.name()
                    current[identity] = cpu_time
                    old = self.previous.get(identity)
                    delta = max(0.0, cpu_time - old) if old is not None else 0.0
                    if old is not None:
                        known += 1
                        usage += delta
                    rss += memory
                    active.append((delta, memory, name))
                    found.append(proc.pid)
                except (psutil.Error, OSError):
                    incomplete = True
                    continue
            interval = now - self.last_sample
            cpu = usage / interval if known and self.last_sample and interval > 0 else None
            self.previous, self.last_sample = current, now
            scope=('partial_tree' if incomplete else 'tree') if tree_available else 'root_only'
            self.peaks[scope] = max(self.peaks[scope], rss)
            return dict(pid=self.pid, cpu=cpu, rss=rss if found else None,
                        peak=self.peaks[scope] if found else None, scope=scope,
                        children=len(children) if found and tree_available else None,
                        active=", ".join(p[2] for p in sorted(active, reverse=True)[:3]))
        except Exception:
            # Keep scientific execution independent of observation failures.
            return dict(pid=self.pid, cpu=None, rss=None, active="Unavailable")


def memory_mib(value: str, cpus: int, nodes: int) -> float:
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGTP]?)([cn]?)", value)
    if not match:
        raise ValueError("unknown Slurm memory unit")
    amount, unit, per = match.groups()
    scale = {'':1, 'K':1/1024, 'M':1, 'G':1024, 'T':1024**2, 'P':1024**3}[unit]
    return float(amount)*scale*(cpus if per == 'c' else nodes)


class SlurmSampler:
    def __init__(self):
        self.next_poll = 0.0

    def sample(self, view: RunView, now: float) -> None:
        if not view.jobs or now < self.next_poll:
            return
        self.next_poll = now + 60
        ids = sorted(view.jobs)
        if any(not re.fullmatch(r"\d+(?:_\d+)?", value) for value in ids):
            return
        try:
            result = subprocess.run(['squeue','--noheader','--array','--jobs',','.join(ids),
                '--format=%i|%T|%M|%N|%r|%C|%m|%D'],capture_output=True,text=True,timeout=5)
            if result.returncode:
                raise OSError(result.stderr.strip())
            rows = []
            for line in result.stdout.splitlines():
                job, state, runtime, node, reason, cpus, memory, nodes = line.split('|')
                if job not in view.jobs:
                    continue
                cpu_count, node_count = int(cpus), int(nodes)
                try:
                    requested_memory = memory_mib(memory,cpu_count,node_count)
                except ValueError:
                    requested_memory = None
                rows.append(dict(id=job,state=state,runtime=runtime,node=node,reason='' if reason=='None' else reason,
                    cpus=cpu_count,memory_mib=requested_memory))
            view.queue_rows = rows
            view.queue_available = True
            view.queue_note = "Queue sampled at " + datetime.now().astimezone().strftime('%H:%M:%S')
        except (OSError, ValueError, subprocess.SubprocessError):
            self.next_poll = now + 120
            view.queue_note = "Queue query unavailable. Keeping the last observation and waiting for completion evidence."


class Renderer:
    """Use one display region. Fall back to plain text if rendering fails and leave the global output streams with their owners."""

    def __init__(self, view: RunView, notebook: bool = False, stream: TextIO | None = None):
        self.view, self.stream = view, stream or sys.stdout
        self.live, self.handle = None, None
        self.last_plain, self.last_time = None, 0.0
        try:
            if notebook:
                from IPython import get_ipython
                from IPython.display import display, HTML
                if getattr(get_ipython(), 'kernel', None) is not None:
                    self.handle = display(HTML(self.html()), display_id=True)
            elif self.stream.isatty() and os.environ.get('TERM') != 'dumb':
                from rich.console import Console
                from rich.live import Live
                from rich.text import Text
                self.live = Live(Text(''), console=Console(file=self.stream), auto_refresh=False,
                    screen=False, transient=False, redirect_stdout=False, redirect_stderr=False)
                self.live.start(refresh=False)
        except Exception:
            self.live, self.handle = None, None

    def html(self) -> str:
        view = self.view
        visible = '<br>'.join(html.escape(line) for line in view.lines())
        def details(title, lines, opened=False):
            text = '\n'.join(str(line) for line in lines)
            return f'<details{" open" if opened else ""}><summary>{title}</summary><pre style="white-space:pre-wrap">{html.escape(text)}</pre></details>'
        phases = [' · '.join([str(k), *value]) for k,value in view.phases.items()]
        return ('<div style="border:1px solid #8888;border-radius:8px;padding:12px;line-height:1.65">'
            +visible+details('Stage details and cache use', [*phases,*view.detail])
            +details('TSS sampling details (see the full log)',view.sampling)
            +details('Error details' if view.status=='Failed' else 'Log and diagnostics (last 40 lines)',view.diagnostics,view.status=='Failed')+'</div>')

    def update(self, significant: bool = False, final: bool = False) -> None:
        now = time.monotonic()
        if not final and now-self.last_time < 1:
            return
        try:
            if self.handle is not None:
                from IPython.display import HTML
                self.handle.update(HTML(self.html()))
            elif self.live is not None:
                from rich.text import Text
                self.live.update(Text('\n'.join(self.view.lines())), refresh=True)
            else:
                key=(self.view.stage,self.view.phase,self.view.status,tuple(self.view.warnings),
                     tuple(self.view.facts.items()),tuple(sorted((r['id'],r['state'],r['reason']) for r in self.view.queue_rows)))
                if not final and key == self.last_plain and now-self.last_time < 300:
                    return
                # In noninteractive logs, emit changes and heartbeats only.
                if self.last_plain is None or final:
                    text='\n'.join(self.view.lines())
                else:
                    text=f'[{datetime.now().astimezone().strftime("%H:%M:%S%z")}] {self.view.status} · {self.view.phase} · Elapsed {duration(now-self.view.started)}'
                    if self.view.progress:
                        text+=' · '+self.view.progress
                    if self.view.warnings:
                        text+=' · Warning: '+next(reversed(self.view.warnings))
                    if self.view.facts:
                        text+=' · '+list(self.view.facts.values())[-1]
                print(text,file=self.stream,flush=True)
                self.last_plain=key
            self.last_time=now
        except Exception:
            self._stop_live()
            self.handle=None
            try:
                print(f'Falling back to plain text. Full log: {self.view.log_path}',file=self.stream,flush=True)
            except Exception:
                pass

    def _stop_live(self):
        if self.live is not None:
            try:
                self.live.stop()
            except Exception:
                pass
            self.live=None

    def close(self):
        self._stop_live()


class _Interrupted(BaseException):
    def __init__(self, signum):
        self.signum=signum


def _stop_command(process: subprocess.Popen, signum: int) -> None:
    """Signal only the new process group. Allow the original entry point to clean up, then reap the group after the timeout."""
    try:
        os.killpg(process.pid, signum)
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=20)
    except subprocess.TimeoutExpired:
        pass
    # Reap remaining group descendants after the parent command cleans up or times out. wait covers the direct child only.
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    process.wait()


def run_displayed(command: list[str], *, mode: str, title: str, log_dir: Path,
                  project: Path | None = None, budget: int | None = None,
                  env: dict | None = None, notebook: bool = False) -> int:
    """Observe a separate child from the parent. Write output directly to disk and avoid scientific file scans."""
    environment=dict(os.environ if env is None else env)
    environment[CHILD_ENV]='1'
    environment['PYTHONUNBUFFERED']='1'
    stamp=datetime.now().astimezone().strftime('%Y%m%dT%H%M%S.%f%z')
    log_path=log_dir/f'{mode}.{stamp}.{os.getpid()}.log'
    log_stream=None
    try:
        log_dir.mkdir(parents=True, exist_ok=True)
        log_stream=log_path.open('xb')
    except OSError as exc:
        try:
            print(f'Cannot create the display log. Using native output: {exc}',file=sys.stderr,flush=True)
        except Exception:
            pass
    view=RunView(mode,title,log_path,project,budget) if log_stream is not None else None
    renderer=Renderer(view,notebook=notebook) if view is not None else None
    process=None
    saved={}
    interrupted_by=None

    def interrupt(signum, _frame):
        nonlocal interrupted_by
        if interrupted_by is None:
            interrupted_by=signum
            # Record signals during launch. Forward signals and reap only after the caller owns the child handle.
            if process is not None:
                raise _Interrupted(signum)

    try:
        with log_stream if log_stream is not None else nullcontext() as log:
            if threading.current_thread() is threading.main_thread():
                signals=(signal.SIGINT,) if notebook else (signal.SIGINT,signal.SIGTERM,signal.SIGHUP)
                for signum in signals:
                    saved[signum]=signal.signal(signum,interrupt)
            if interrupted_by is not None:
                raise _Interrupted(interrupted_by)
            process=subprocess.Popen(command,env=environment,stdout=log,
                                     stderr=subprocess.STDOUT if log is not None else None,
                                     start_new_session=True)
            if interrupted_by is not None:
                raise _Interrupted(interrupted_by)
            if notebook and saved:
                signal.signal(signal.SIGINT,saved[signal.SIGINT])
                saved.clear()
            # Keep native streams if logging is unavailable. Execution and interruption retain the same process-group ownership.
            if log is None:
                code=process.wait()
                return 128-code if code < 0 else code
            sampler=ProcessSampler(process.pid)
            queue=SlurmSampler()
            cursors={log_path:LogCursor(log_path)}
            last_sample=0.0
            while True:
                code=process.poll()
                changed=False
                # Read bounded chunks on each iteration and drain all readable logged output at completion.
                for cursor in list(cursors.values()):
                    for line in cursor.read(final=code is not None):
                        # Doctor redirects validation stdout to the detail log. Read the summary file for complete stage status.
                        if (mode == 'doctor' and view.summary_log is not None and cursor.path == log_path
                                and not re.match(r'^(?:ERROR:|Traceback|\w+Error:)',line)):
                            continue
                        try:
                            changed=view.consume(line) or changed
                        except Exception:
                            pass  # Leave the child's result authoritative and record the complete original text.
                    if cursor.read_failed:
                        view.warnings['Some log files are temporarily unreadable. The original logs and child exit code are preserved.'] = 1
                for source in (view.result_log, view.summary_log):
                    if source is not None and source not in cursors:
                        cursors[source]=LogCursor(source)
                now=time.monotonic()
                if now-last_sample >= 2:
                    resources=sampler.sample(now)
                    if resources.get('rss') is None:
                        # Retain historical peaks but drop current CPU and RSS when observations become unavailable.
                        resources['peak']=view.resources.get('peak')
                        resources['scope']=view.resources.get('scope')
                    view.resources=resources
                    last_sample=now
                queue.sample(view,now)
                renderer.update(significant=changed)
                if code is not None:
                    try:
                        # Allow exited commands to finish even when diagnostic files become unreadable.
                        drained=all(c.offset >= c.path.stat().st_size for c in cursors.values()
                                    if not c.read_failed and c.path.exists())
                    except OSError:
                        drained=True
                    if drained:
                        break
                else:
                    time.sleep(0.2)
            code=128-code if code < 0 else code
            view.finish(code)
            if code:
                try:
                    print(f'ERROR: Child command failed (exit code {code}). Full log: {log_path}',file=sys.stderr,flush=True)
                    print('\n'.join(list(view.diagnostics)[-8:]),file=sys.stderr,flush=True)
                except Exception:
                    pass
            try:
                log.write(('\n[Alopex observation] '+json.dumps(dict(exit_code=code,
                    elapsed_seconds=time.monotonic()-view.started,resources=view.resources,
                    resource_scope=('sampled main-process RSS; process-tree enumeration unavailable' if view.resources.get('scope')=='root_only'
                                    else 'sampled readable-process RSS sum only; some processes unavailable'
                                    if view.resources.get('scope')=='partial_tree'
                                    else 'sampled local process-tree RSS sum; shared pages may repeat; not remote or exact peak'
                                    if view.resources.get('scope')=='tree' else 'unavailable')),ensure_ascii=False)+'\n').encode())
            except OSError:
                pass
            renderer.update(final=True)
            return code
    except (KeyboardInterrupt,_Interrupted) as exc:
        signum=exc.signum if isinstance(exc,_Interrupted) else signal.SIGINT
        if process is not None:
            _stop_command(process,signum)
        if view is not None:
            view.finish(128+signum,interrupted=True)
            renderer.update(final=True)
        if notebook:
            raise KeyboardInterrupt from None
        return 128+signum
    finally:
        for signum,handler in saved.items():
            signal.signal(signum,handler)
        if process is not None and process.poll() is None:
            _stop_command(process,signal.SIGTERM)
        if renderer is not None:
            renderer.close()
