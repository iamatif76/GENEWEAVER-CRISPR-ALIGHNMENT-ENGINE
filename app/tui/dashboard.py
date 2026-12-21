
import httpx

from textual.app import App, ComposeResult
from textual.containers import Vertical, Horizontal
from textual.widgets import (
    Static,
    Header,
    Footer,
    ProgressBar,
    Input,
    Button,
    DataTable,
)


API_BASE_URL = "http://127.0.0.1:8000/api/v1"
PAGE_SIZE = 10


class GeneWeaverDashboard(App):

    CSS = """
    Screen {
        background: #101820;
    }

    .panel {
        border: round #00bcd4;
        padding: 1;
        margin: 1;
        height: auto;
        min-height: 5;
    }

    .panel-content {
        color: white;
        height: auto;
    }
    #genome-info,
    #guide-info {
        width: 1fr;
        height: auto;
        min-height: 5;
    }
    #info-row {
        width: 100%;
        height: 9;
    }
    Input {
        margin: 1;
    }

    Button {
        margin: 1;
    }

    DataTable {
        height: 14;
        margin: 1;
    }

    #pagination {
        height: auto;
        align: center middle;
    }

    #page-label {
        width: 16;
        content-align: center middle;
    }
    """

    def __init__(self):
        super().__init__()

        self.poll_timer = None
        self.refresh_in_progress = False
        self.consecutive_failures = 0

        self.current_genome_id = None
        self.job_status = None

        self.current_job_id = None
        self.current_page = 0
        self.total_alignments = 0
        self.results_loaded_for_job = None
        self.pagination_loading = False

    def compose(self) -> ComposeResult:
        yield Header()

        with Vertical(classes="panel"):
            yield Static("GENEWEAVER ALIGNMENT DASHBOARD")

            yield Input(
                placeholder="Enter Alignment Job ID",
                id="job-id",
            )

            yield Button(
                "Track Alignment",
                id="track-button",
                variant="primary",
            )

            yield Static(
                "Status: Waiting for Job ID",
                id="connection-status",
            )

        with Horizontal(id="info-row"):
            yield Static(
                "GENOME INFORMATION\nGenome: Not loaded\nLength: --\nChromosomes: --",
                id="genome-info",
                classes="panel panel-content",
            )

            yield Static(
                "GUIDE RNA INFORMATION\nGuide RNA: --\nPAM: --\nMax mismatches: --",
                id="guide-info",
                classes="panel panel-content",
            )
        with Vertical(classes="panel"):
            yield Static(
                "ALIGNMENT PROGRESS",
                classes="panel-content",
            )

            yield Static(
                "Status: Waiting",
                id="progress-status",
                classes="panel-content",
            )

            yield Static(
                "Progress: 0%",
                id="progress-label",
                classes="panel-content",
            )

            yield ProgressBar(
                total=100,
                show_eta=False,
                id="alignment-progress",
            )

        with Vertical(classes="panel"):
            yield Static(
                "ALIGNMENT RESULTS",
                id="results-summary",
                classes="panel-content",
            )

            yield Static(
                "Waiting for alignment results...",
                id="results-status",
                classes="panel-content",
            )

            yield DataTable(id="alignment-table")

            with Horizontal(id="pagination"):
                yield Button(
                    "Previous",
                    id="prev-page",
                    disabled=True,
                )

                yield Static(
                    "Page 1 / 1",
                    id="page-label",
                )

                yield Button(
                    "Next",
                    id="next-page",
                    disabled=True,
                )

        yield Footer()

    def on_mount(self) -> None:
        table = self.query_one("#alignment-table", DataTable)

        table.add_columns(
            "Chromosome",
            "Start",
            "End",
            "Strand",
            "Mismatches",
            "Score",
            "Risk",
        )

    async def on_button_pressed(self, event: Button.Pressed) -> None:

        button_id = event.button.id

        if button_id == "prev-page":
            if self.pagination_loading:
                return

            if self.current_page > 0:
                self.current_page -= 1
                await self.load_alignment_results()
            return

        if button_id == "next-page":
            if self.pagination_loading:
                return

            total_pages = max(
                1,
                (self.total_alignments + PAGE_SIZE - 1) // PAGE_SIZE,
            )

            if self.current_page + 1 < total_pages:
                self.current_page += 1
                await self.load_alignment_results()
            return

        if button_id != "track-button":
            return

        job_id = self.query_one("#job-id", Input).value.strip()

        if not job_id:
            self.query_one("#connection-status", Static).update(
                "Please enter a Job ID."
            )
            return

        if self.poll_timer is not None:
            self.poll_timer.stop()
            self.poll_timer = None

        self.current_job_id = job_id
        self.current_genome_id = None
        self.consecutive_failures = 0
        self.job_status = None
        self.current_page = 0
        self.total_alignments = 0
        self.results_loaded_for_job = None

        self.query_one("#alignment-table", DataTable).clear(
            columns=False
        )
        self.query_one("#genome-info", Static).update(
            "GENOME INFORMATION\nGenome: Not loaded\nLength: --\nChromosomes: --"
        )

        self.query_one("#guide-info", Static).update(
            "GUIDE RNA INFORMATION\nGuide RNA: --\nPAM: --\nMax mismatches: --"
        )

        self.query_one("#progress-status", Static).update(
            "Status: Waiting for job information"
        )

        self.query_one("#progress-label", Static).update(
            "Progress: 0%"
        )

        self.query_one("#alignment-progress", ProgressBar).update(
            progress=0
        )

        self.query_one("#results-summary", Static).update(
            "ALIGNMENT RESULTS\nWaiting for alignment summary..."
        )

        self.query_one("#results-status", Static).update(
            "Waiting for alignment results..."
        )

        self.update_pagination_controls()
        self.query_one("#connection-status", Static).update(
            "Connecting to GeneWeaver API..."
        )

        track_button = self.query_one("#track-button", Button)

        track_button.disabled = True
        track_button.label = "Connecting..."

        try:
            await self.refresh_job(job_id)
        finally:
            track_button.label = "Track Alignment"
            track_button.disabled = False

        if self.job_status not in ("completed", "failed"):
            self.poll_timer = self.set_interval(
                2.0,
                lambda: self.refresh_job(job_id),
            )


    async def refresh_job(self, job_id: str) -> None:

        if job_id != self.current_job_id:
            return

        if self.refresh_in_progress:
            return

        self.refresh_in_progress = True

        try:
            async with httpx.AsyncClient(timeout=5.0) as client:

                response = await client.get(
                    f"{API_BASE_URL}/jobs/{job_id}"
                )

                response.raise_for_status()
                job = response.json()

                # Guide RNA information
                self.query_one("#guide-info", Static).update(
                    "GUIDE RNA INFORMATION\n"
                    f"Guide RNA: {job.get('guide_sequence', '--')}\n"
                    f"PAM: {job.get('pam_pattern', '--')}\n"
                    f"Max mismatches: {job.get('max_mismatches', '--')}"
                )

                # Progress information
                progress = max(
                    0,
                    min(100, int(job.get("progress_percent", 0))),
                )

                status = job.get("status", "unknown")
                self.job_status = status

                status_messages = {
                    "pending": "Waiting to start...",
                    "running": "Alignment in progress...",
                    "completed": "Alignment completed successfully!",
                    "failed": "Alignment failed.",
                }

                status_message = status_messages.get(
                    status.lower(),
                    f"Unknown job status: {status}",
                )

                self.query_one("#progress-status", Static).update(
                    f"Status: {status_message}"
                )

                self.query_one("#progress-label", Static).update(
                    f"Progress: {progress}%"
                )

                self.query_one(
                    "#alignment-progress", ProgressBar
                ).update(progress=progress)

                # Genome information
                genome_id = job.get("genome_id")

                if genome_id and genome_id != self.current_genome_id:
                    try:
                        genome_response = await client.get(
                            f"{API_BASE_URL}/genomes/{genome_id}"
                        )

                        genome_response.raise_for_status()
                        genome = genome_response.json()

                        self.query_one("#genome-info", Static).update(
                            "GENOME INFORMATION\n"
                            f"Genome: {genome.get('name', 'Unknown')}\n"
                            f"Length: {genome.get('total_bases', 0):,} bases\n"
                            f"Chromosomes: {genome.get('chromosome_count', '--')}"
                        )

                        self.current_genome_id = genome_id

                    except (httpx.HTTPError, ValueError, KeyError, TypeError) as exc:
                        self.query_one("#genome-info", Static).update(
                            f"GENOME INFORMATION\nUnable to load genome: {exc}"
                        )

                # Alignment summary
                summary = job.get("summary") or {}

                self.total_alignments = summary.get(
                    "total_alignments", 0
                )

                self.query_one("#results-summary", Static).update(
                    "ALIGNMENT RESULTS\n"
                    f"Total alignments: {self.total_alignments}\n"
                    f"Exact matches: {summary.get('exact_matches', 0)}\n"
                    f"High risk: {summary.get('high_risk_count', 0)}\n"
                    f"Moderate risk: {summary.get('moderate_risk_count', 0)}\n"
                    f"Low risk: {summary.get('low_risk_count', 0)}"
                )

                # Fetch individual results after completion
                if status == "completed":

                    if self.results_loaded_for_job != job_id:
                        self.current_page = 0

                        results_loaded = await self.load_alignment_results()

                        if results_loaded:
                            self.results_loaded_for_job = job_id

                # Stop polling after completion or failure
                if status in ("completed", "failed"):

                    if self.poll_timer is not None:
                        self.poll_timer.stop()
                        self.poll_timer = None

                    if status == "failed":
                        error = job.get("error_message") or "Unknown error"

                        self.query_one("#progress-status", Static).update(
                            f"Status: FAILED\nError: {error}"
                        )

                # Connection recovery notification
                if self.consecutive_failures > 0:

                    self.query_one("#connection-status", Static).update(
                        "API connection restored after "
                        f"{self.consecutive_failures} failed attempt(s)."
                    )

                else:
                    self.query_one("#connection-status", Static).update(
                        "Connected to GeneWeaver API"
                    )

                # Reset failure counter after successful refresh
                self.consecutive_failures = 0

        except httpx.HTTPStatusError as exc:

            if exc.response.status_code == 404:

                message = (
                    f"Job {job_id} not found. "
                    "Check the job ID and try again."
                )

                self.query_one("#connection-status", Static).update(
                    message
                )

                if self.poll_timer is not None:
                    self.poll_timer.stop()
                    self.poll_timer = None

            else:
                self.consecutive_failures += 1

                self.query_one("#connection-status", Static).update(
                    f"Temporary API error: HTTP "
                    f"{exc.response.status_code}. "
                    f"Retry attempt: {self.consecutive_failures}"
                )

        except httpx.RequestError:

            self.consecutive_failures += 1

            self.query_one("#connection-status", Static).update(
                "Cannot connect to API. "
                f"Retry attempt: {self.consecutive_failures}"
            )

        except (ValueError, KeyError, TypeError) as exc:

            self.query_one("#connection-status", Static).update(
                f"Invalid API response: {exc}"
            )
        finally:
            self.refresh_in_progress = False

    async def load_alignment_results(self) -> bool:

        if not self.current_job_id:
            return False


        results_status = self.query_one(
            "#results-status", Static
        )

        self.pagination_loading = True
        self.update_pagination_controls()

        results_status.update("Loading alignment results...")

        try:
            offset = self.current_page * PAGE_SIZE

            async with httpx.AsyncClient(timeout=10.0) as client:

                response = await client.get(
                    f"{API_BASE_URL}/jobs/{self.current_job_id}/results",
                    params={
                        "limit": PAGE_SIZE,
                        "offset": offset,
                    },
                )

                response.raise_for_status()
                results = response.json()

                if not isinstance(results, list):
                    raise ValueError("Expected a list of alignment results.")

            table = self.query_one("#alignment-table", DataTable)

            table.clear(columns=False)
            for hit in results:

                table.add_row(
                    str(hit.get("chromosome", "--")),
                    str(hit.get("start_position", "--")),
                    str(hit.get("end_position", "--")),
                    str(hit.get("strand", "--")),
                    str(hit.get("mismatch_count", "--")),
                    str(hit.get("score", "--")),
                    str(hit.get("risk_category", "--")).upper(),
                )



            if self.total_alignments == 0:
                results_status.update(
                    "No alignment hits found for this job."
                )
            else:
                start = offset + 1
                end = min(offset + len(results), self.total_alignments)

                results_status.update(
                    f"Showing results {start}-{end} "
                    f"of {self.total_alignments}"
                )

            self.update_pagination_controls()
            return True

        except httpx.HTTPStatusError as exc:

            results_status.update(
                f"Could not load results: HTTP {exc.response.status_code}"
            )
            return False
        except httpx.RequestError:

            results_status.update(
                "Network error while loading alignment results."
            )
            return False
        except (ValueError, TypeError, KeyError) as exc:

            results_status.update(
                f"Invalid alignment results: {exc}"
            )
            return False
        finally:
            self.pagination_loading = False
            self.update_pagination_controls()
    def update_pagination_controls(self) -> None:
        total_pages = max(
            1,
            (self.total_alignments + PAGE_SIZE - 1) // PAGE_SIZE,
        )

        self.query_one("#page-label", Static).update(
            f"Page {self.current_page + 1} / {total_pages}"
        )

        prev_button = self.query_one("#prev-page", Button)
        next_button = self.query_one("#next-page", Button)

        prev_button.disabled = (
            self.pagination_loading or self.current_page == 0
        )

        next_button.disabled = (
            self.pagination_loading
            or self.current_page + 1 >= total_pages
        )
if __name__ == "__main__":
    GeneWeaverDashboard().run()
