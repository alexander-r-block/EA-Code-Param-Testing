# Scripts for checking EA Code Parameters
These scripts are to accompany the parameter calculations from our paper at <https://eprint.iacr.org/2024/1871>.
They compute the failure probability that the expander matrices $$\mathbf{E}_1$$ and $$\mathbf{E}_2$$ do not have distance at least $$\delta$$.
These probabilities are calculated via Equations (7) and (11) in the current version of the ePrint paper.

## Running the Scripts
- `Ea-Code-Expander-Parameter-Check.sage` only needs `sagemath` installed. See the [installation guide](https://doc.sagemath.org/html/en/installation/index.html).
- `EA-Code-Expander-Parameter-Check.ipynb` needs `sagemath` and `jupyter-notebook` installed. Some distributions of `sagemath` (e.g., on Arch Linux) package `jupyter` with `sagemath`.
- `ea-expander-test.jl` needs `julia` installed. See the [installation guide](https://julialang.org/install/).

### EA-Code-Expander-Parameter-Check.sage
This is a simple sage script computing the probabilities.
To run from the command line, simply execute `sage EA-Code-Expander-Parameter-Check.sage`.

### EA-Code-Expander-Parameter-Check.ipynb
This is the interactive notebook for running the sage script.
To run in the interactive notebook, perform the following steps in your terminal.
- `cd` into the folder which contains this notebook.
- Execute `sage -n jupyter`.
In a moment, the jupyter notebook will launch and should open in your browser on `localhost`.
If this doesn't happen, follow the directions printed into your terminal.
- In jupyter, open `EA-Code-Expander-Parameter-Check.ipynb`.
- Execute the cell containing the script.

### ea-expander-test.jl
This is a julia script for computing the probabilities.
It provides two functions `calc_prob_1()` (for the matrix $$\mathbf{E}_1$$) and `calc_prob_2()` (for matrix $$\mathbf{E}_2$$).
To use these functions, perform the following steps in your terminal.
- `cd` into the folder which contains the script.
- Execute the `julia` command.
- In the interactive julia environment:
    - run `include("ea-expander-test.jl")`;
    - run `calc_prob_1()` or `calc_prob_2()`;
    - wait for the output.
- In the above, you can perform the following modifications:
    - run `s1 = calc_prob_1()` to store the result in variable `s1`;
    - run `setprecision(calc_prob_1, BigFloat, 1000)` to run function `calc_prob_1` with the precision of `BigFloat` set to `1000` bits.

## Adjusting Parameters
All the parameters for the expander are defined at the top of each file.
You can adjust these parameters to check different failure probabilities.

### Note for Julia
If you would like to change $$\beta, \epsilon, \delta$$ or any other values to non-integer or non-rationals, you should change the types to `BigFloat`.


## Additional Notes
As of the latest commit to the repository, the scripts have been run with the parameters in Section 6 of the ePrint paper.
The scripts confirm that the probability (computed via Equation (7), not the asymptotic upper bound) the matrix $$\mathbf{E}_1$$ has distance $$< \delta = 1/10$$ is at most $$< 2^{-100}$$.
For the matrix $$\mathbf{E}_2$$, the probability (computed via Equation (11), not the asymptotic upper bound) has distance $$< \delta = 1/10$$ is vanishing (the scripts output $$0$$).

### Environment
- **OS**: CachyOS x86_64 (variant of Arch Linux)
- **Kernel**: Linux 6.12.53-2-cachyos-lts-lto
- **CPU**: AMD Ryzen 7 7840U (16) @ 3.30 GHz
- **GPU**: AMD Radeon 780M Graphics [Integrated]
- **Memory**: 30.66 GiB

### Software
- `sage` version 10.7
- `julia` version 1.12.1
