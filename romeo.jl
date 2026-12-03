#!/usr/bin/env -S julia --color=yes --startup-file=no --threads=auto

## Usage

# Call with: `<path-to-file>/romeo.jl ARGS`
# On windows use: `julia --threads=auto <path-to-file>/romeo.jl ARGS`

# Example call:
# `./romeo.jl -p phase.nii.gz -m mag.nii.gz -t [0.025 0.05] -o output.nii.gz

import Pkg
Pkg.activate(@__DIR__)
try
    using ROMEO, MriResearchTools
catch
    Pkg.add(["ROMEO", "MriResearchTools"])
    using ROMEO, MriResearchTools
end

# an environment from an older romeo.jl keeps ROMEO < 2, whose command line needs ArgParse
pkgversion(ROMEO) < v"2" && error("romeo.jl needs ROMEO 2 or newer: run `import Pkg; Pkg.activate(raw\"$(@__DIR__)\"); Pkg.update()` once")

@time msg = unwrapping_main(ARGS)
exit(msg)
