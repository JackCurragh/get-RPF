FROM ghcr.io/prefix-dev/pixi:latest

WORKDIR /app

# Copy configuration files
COPY pyproject.toml pixi.lock* ./

# Cache the locked runtime independently of source changes.
RUN pixi install --locked

# Copy source code
COPY src/ ./src/
COPY README.md LICENSE ./
COPY scripts/run_preparation_canary.py ./scripts/run_preparation_canary.py

# Install dependencies (including STAR from bioconda via pixi)
# Install dependencies and the package itself
RUN pixi run python -m pip install --no-deps .

# Add the pixi environment to PATH so Nextflow can find the executable
ENV PATH="/app/.pixi/envs/default/bin:$PATH"
ENV PYTHONPATH="/app/src"

# Default command
CMD ["getRPF", "--help"]
