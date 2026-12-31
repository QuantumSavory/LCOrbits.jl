using BenchmarkTools
using LCOrbits

const SUITE = BenchmarkGroup()

# Read the artifact once before timing the summary.
lcorbits_summary(5)
SUITE["lcorbits_summary(5)"] = @benchmarkable lcorbits_summary(5)
