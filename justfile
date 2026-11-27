# justfile for rammappy

set shell := ["bash", "-uc"]

# Print available commands
default:
    @just --list

# --- Development ---

# Install dependencies and build the extension in development mode
install:
    uv sync


# Build the Rust extension in development mode
build:
    uv sync

# Run the test suite
test: install
    cargo nextest run --no-default-features
    uv run pytest tests/

# --- Linting & Formatting ---

# Run all formatters (Rust + Python)
fmt: fmt-rust fmt-python

# Check formatting without modifying files (useful for CI)
fmt-check: fmt-check-rust fmt-check-python

# Run all linters (Rust + Python)
lint: lint-rust lint-python

# Format Rust code
fmt-rust:
    cargo fmt

# Format Python code
fmt-python:
    uv run ruff format .

# Check Rust formatting
fmt-check-rust:
    cargo fmt -- --check

# Check Python formatting
fmt-check-python:
    uv run ruff format --check .

# Lint Rust code
lint-rust:
    cargo clippy --all-targets --all-features -- -D warnings

# Lint Python code
lint-python:
    uv run ruff check .
    uv run ty check .

# --- CI & Publishing ---

# Run the full CI pipeline locally (format check, lint, test)
ci: fmt-check lint test

# Build production wheels
build-wheels:
    rm -rf target/wheels
    uvx maturin build --release

# Set version in Cargo.toml (useful in CI to sync with git tag)
set-version VERSION:
    uv run python -c "import re; content = open('Cargo.toml').read(); content = re.sub(r'^version\s*=\s*\".*\"', 'version = \"' + '{{VERSION}}'.lstrip('v') + '\"', content, flags=re.MULTILINE); open('Cargo.toml', 'w').write(content)"

# Publish to PyPI
publish: build-wheels
    uvx maturin upload target/wheels/*

# --- Documentation ---

# Build and serve the documentation locally
docs:
    mkdir -p docs
    cp README.md docs/index.md
    cp CONTRIBUTING.md docs/contributing.md
    cp CHANGELOG.md docs/CHANGELOG.md
    uv run zensical serve

# Test if documentation can be built without warnings or errors
docs-test:
    mkdir -p docs
    cp README.md docs/index.md
    cp CONTRIBUTING.md docs/contributing.md
    cp CHANGELOG.md docs/CHANGELOG.md
    uv run zensical build -s

# Build the documentation into a static site
docs-build:
    mkdir -p docs
    cp README.md docs/index.md
    cp CONTRIBUTING.md docs/contributing.md
    cp CHANGELOG.md docs/CHANGELOG.md
    uv run zensical build

# --- Cleanup ---

# Clean build artifacts
clean:
    cargo clean
    rm -rf .venv
    rm -f rammappy.so
    rm -rf rammappy
    rm -rf target/wheels
    rm -rf site
    rm -f docs/index.md docs/contributing.md docs/CHANGELOG.md
    find . -type d -name "__pycache__" -exec rm -rf {} +
