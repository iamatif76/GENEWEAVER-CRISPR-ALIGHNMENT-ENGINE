
import httpx

from textual.app import App, ComposeResult
from textual.containers import Vertical
from textual.widgets import (
    Static,
    Header,
    Footer,
    ProgressBar,
    Input,
    Button,
)


API_BASE_URL = "http://127.0.0.1:8000/api/v1"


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

    Input {
        margin: 1;
    }

    Button {
        margin: 1;
    }
    """

    def __init__(self):
        super().__init__()
        self.poll_timer = None
        self.current_genome_id = None
        self.job_status = None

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

        yield Static(
            "ALIGNMENT RESULTS\nNo results available yet.",
            id="alignment-results",
            classes="panel panel-content",
        )

        yield Footer()

    async def on_button_pressed(self, event: Button.Pressed) -> None:
        if event.button.id != "track-button":
            return

        job_id = self.query_one("#job-id", Input).value.strip()

        if not job_id:
            self.query_one("#connection-status", Static).update(
                "Please enter a Job ID."
            )
            return

        # Stop polling the previous job, if any.
        if self.poll_timer is not None:
            self.poll_timer.stop()
            self.poll_timer = None

        self.current_genome_id = None
        self.job_status = None

        self.query_one("#connection-status", Static).update(
            "Connecting to GeneWeaver API..."
        )

        await self.refresh_job(job_id)

        if self.job_status not in ("completed", "failed"):
            self.poll_timer = self.set_interval(
                1.0,
                lambda: self.refresh_job(job_id),
            )

    async def refresh_job(self, job_id: str) -> None:
        try:
            async with httpx.AsyncClient(timeout=5.0) as client:

                response = await client.get(
                    f"{API_BASE_URL}/jobs/{job_id}"
                )

                response.raise_for_status()
                job = response.json()

                # Update guide RNA information.
                self.query_one("#guide-info", Static).update(
                    "GUIDE RNA INFORMATION\n"
                    f"Guide RNA: {job.get('guide_sequence', '--')}\n"
                    f"PAM: {job.get('pam_pattern', '--')}\n"
                    f"Max mismatches: {job.get('max_mismatches', '--')}"
                )

                # Update real progress from the backend.
                progress = max(
                    0,
                    min(100, int(job.get("progress_percent", 0))),
                )

                status = job.get("status", "unknown")
                self.job_status = status

                self.query_one("#progress-status", Static).update(
                    f"Status: {status.upper()}"
                )

                self.query_one("#progress-label", Static).update(
                    f"Progress: {progress}%"
                )

                self.query_one(
                    "#alignment-progress", ProgressBar
                ).update(progress=progress)

                self.query_one("#connection-status", Static).update(
                    "Connected to GeneWeaver API"
                )

                # Fetch genome metadata when the genome changes.
                genome_id = job.get("genome_id")

                if genome_id and genome_id != self.current_genome_id:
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

                # Display result summary when available.
                summary = job.get("summary") or {}

                self.query_one("#alignment-results", Static).update(
                    "ALIGNMENT RESULTS\n"
                    f"Total alignments: {summary.get('total_alignments', 0)}\n"
                    f"Exact matches: {summary.get('exact_matches', 0)}\n"
                    f"High risk: {summary.get('high_risk_count', 0)}\n"
                    f"Moderate risk: {summary.get('moderate_risk_count', 0)}\n"
                    f"Low risk: {summary.get('low_risk_count', 0)}"
                )

                # Stop polling when the job reaches a terminal state.
                if status in ("completed", "failed"):
                    if self.poll_timer is not None:
                        self.poll_timer.stop()
                        self.poll_timer = None

                    if status == "failed":
                        error = job.get("error_message") or "Unknown error"

                        self.query_one("#connection-status", Static).update(
                            f"Alignment failed: {error}"
                        )

        except httpx.HTTPStatusError as exc:
            if exc.response.status_code == 404:
                message = "Job ID not found. Check the ID and try again."
            else:
                message = f"API error: HTTP {exc.response.status_code}"

            self.query_one("#connection-status", Static).update(message)

            if self.poll_timer is not None:
                self.poll_timer.stop()
                self.poll_timer = None

        except httpx.RequestError:
            self.query_one("#connection-status", Static).update(
                "Cannot connect to API. Is the FastAPI server running?"
            )

        except (ValueError, KeyError) as exc:
            self.query_one("#connection-status", Static).update(
                f"Invalid API response: {exc}"
            )


if __name__ == "__main__":
    GeneWeaverDashboard().run()
