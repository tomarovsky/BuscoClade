"""Keep full local workflows out of ordinary pytest runs."""


def pytest_addoption(parser):
    group = parser.getgroup("BuscoClade")
    group.addoption("--e2e", choices=("dry-run", "run"), help="Plan or execute local workflows")
    group.addoption("--e2e-clean", action="store_true", help="Remove previous E2E results before a full run")
    group.addoption("--e2e-cores", type=int, default=8, help="Maximum local cores per workflow")
