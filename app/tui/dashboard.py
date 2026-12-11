
from textual.app import App, ComposeResult
from textual.widgets import Static, Header, Footer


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
    """

    def compose(self) -> ComposeResult:
        yield Header()

        yield Static(
            "GENOME INFORMATION\nGenome: Not loaded\nLength: --",
            classes="panel panel-content"
        )

        yield Static(
            "GUIDE RNA INFORMATION\nGuide RNA: Not loaded\nPAM: --",
            classes="panel panel-content"
        )

        yield Static(
            "ALIGNMENT PROGRESS\nStatus: Waiting for input\nProgress: 0%",
            classes="panel panel-content"
        )

        yield Static(
            "ALIGNMENT RESULTS\nNo alignment results yet.",
            classes="panel panel-content"
        )

        yield Footer()


if __name__ == "__main__":
    GeneWeaverDashboard().run()
