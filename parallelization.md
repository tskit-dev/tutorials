---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.12
    jupytext_version: 1.9.1
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

```{currentmodule} tskit
```

(sec_parallelization)=

# _Parallelization_
% remove underscores in title when tutorial is complete or near-complete

When performing large calculations it's often useful to split the
work over multiple processes or threads. The ``tskit`` API can
be used without issues across multiple processes, and the Python
{mod}`multiprocessing` module often provides a very effective way to
work with many replicate simulations in parallel.

When we wish to work with a single very large dataset, however, threads can
offer better resource usage because of the shared memory space. The Python
{mod}`threading` library gives a very simple interface to lightweight CPU
threads and allows us to perform several CPU intensive tasks in parallel. The
``tskit`` API is designed to allow multiple threads to work in parallel when
CPU intensive tasks are being undertaken.

:::{note}
In the CPython implementation the 
[Global Interpreter Lock](https://wiki.python.org/moin/GlobalInterpreterLock) ensures that
only one thread executes Python bytecode at one time. This means that
Python code does not parallelise well across threads, but avoids a large
number of nasty pitfalls associated with multiple threads updating
data structures in parallel. Native C extensions like ``numpy`` and ``tskit``
release the GIL while expensive tasks are being performed, therefore
allowing these calculations to proceed in parallel.
:::


## Running independent simulation replicates

Each worker can simulate a replicate and return a small summary. Assign each
replicate its own seed before starting the workers, so the same seeds produce
the same results regardless of which worker runs them.

Save the example as `simulate_replicates.py` and run it with
`python simulate_replicates.py`. The top-level worker function and the
`if __name__ == "__main__"` guard let the example run on platforms that
start each worker in a fresh Python interpreter.

```python
from concurrent.futures import ProcessPoolExecutor
import multiprocessing

import msprime


def simulate(seed):
    ts = msprime.sim_ancestry(
        samples=4,
        ploidy=1,
        population_size=100,
        sequence_length=100,
        recombination_rate=1e-4,
        random_seed=seed,
    )
    return seed, ts.num_trees, ts.first().total_branch_length


if __name__ == "__main__":
    seeds = [41, 42, 43, 44]
    serial = [simulate(seed) for seed in seeds]
    with ProcessPoolExecutor(
        max_workers=2, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        parallel = list(pool.map(simulate, seeds))
    assert parallel == serial
    for seed, num_trees, branch_length in parallel:
        print(seed, num_trees, branch_length)
```

`pool.map` returns summaries in the order of the input seeds, even if the
workers finish in a different order. If a large input tree sequence is
already stored on disk, pass its path to each worker and open it there with
{func}`tskit.load`. Sending the entire tree-sequence object requires
serializing it and copying those bytes between processes.

:::{todo}
Add a threading example, such as calculating pairwise statistics between sample
sets in parallel. Add an example that passes paths to workers and loads tree
sequences within each worker.
:::
