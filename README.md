# Robot Task Allocation

A compact MATLAB study of task sequencing for robots whose dispensing changes their payload, travel cost and remaining energy. It compares predictive allocation with matched baselines, small exact cases, ablations and scalability experiments.

## Getting started

Base MATLAB with digraph support; no optimization toolbox is required by this two-file implementation.

Run from the repository root:

```sh
matlab -batch "results = main('quick');"
```

## Project structure

`main.m` contains user-adjustable settings and the workflow. `allocation_functions.m` implements the models, allocation policies, checks and reporting. Generated files go to results/.

## Configuration

Edit fleet, graph, payload and energy settings near the top of `main.m`. The `quick` mode uses a reduced experiment budget and writes its tables and figures to `results/`.
