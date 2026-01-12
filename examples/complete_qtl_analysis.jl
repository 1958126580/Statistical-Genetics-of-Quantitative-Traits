# =============================================================================
# Complete QTL Mapping Example
# Demonstrates the full workflow for QTL analysis
# =============================================================================

using QuantitativeGenetics
using Random
using Statistics

println("=" ^ 60)
println("QuantitativeGenetics.jl - Complete QTL Analysis Example")
println("=" ^ 60)

# Set random seed for reproducibility
Random.seed!(12345)

# =============================================================================
# Step 1: Generate Simulated Data
# =============================================================================

println("\n--- Step 1: Generating Simulated Data ---\n")

# Simulation parameters
n_individuals = 200
n_markers = 50
n_qtl = 3
qtl_positions = [10, 25, 40]  # QTL at markers 10, 25, 40
qtl_effects = [5.0, 3.0, 2.0]  # Additive effects

# Generate backcross genotypes (0 or 1)
genotypes = rand(0:1, n_individuals, n_markers)

# Generate map positions (2 cM spacing)
map_positions = collect(0.0:2.0:Float64(n_markers-1)*2)

# Generate phenotypes with QTL effects
phenotypes = fill(50.0, n_individuals)  # Baseline mean

for (pos, effect) in zip(qtl_positions, qtl_effects)
    phenotypes .+= effect .* genotypes[:, pos]
end

# Add environmental noise
phenotypes .+= randn(n_individuals) .* 3.0

println("  Generated $(n_individuals) individuals")
println("  $(n_markers) markers spanning $(map_positions[end]) cM")
println("  $(n_qtl) QTL with effects: $(qtl_effects)")
println("  Phenotype mean: $(round(mean(phenotypes), digits=2))")
println("  Phenotype SD: $(round(std(phenotypes), digits=2))")

# =============================================================================
# Step 2: Single Marker Analysis
# =============================================================================

println("\n--- Step 2: Single Marker Analysis ---\n")

# Analyze each marker
single_marker_results = []
for j in 1:n_markers
    result = single_marker_analysis(phenotypes, genotypes[:, j], design=:backcross)
    push!(single_marker_results, (position=map_positions[j], lod=result.lod, p=result.p_value))
end

# Find significant markers (p < 0.01)
significant = filter(r -> r.p < 0.01, single_marker_results)
println("  Markers with p < 0.01: $(length(significant))")
for r in significant
    println("    Position $(r.position) cM: LOD = $(round(r.lod, digits=2))")
end

# =============================================================================
# Step 3: Interval Mapping (Haley-Knott)
# =============================================================================

println("\n--- Step 3: Interval Mapping (Haley-Knott) ---\n")

# Run genome-wide scan
im_result = haley_knott_scan(phenotypes, genotypes, map_positions, 
                              design=:backcross, step=1.0)

println("  Scanned $(length(im_result.positions)) positions")
println("  Maximum LOD: $(round(im_result.max_lod, digits=2))")
println("  Peak position: $(round(im_result.max_position, digits=1)) cM")

# Find all peaks above threshold
threshold = 3.0
peaks = findall(l -> l > threshold, im_result.lod)
println("  Positions with LOD > $threshold: $(length(peaks))")

# =============================================================================
# Step 4: LOD Support Intervals
# =============================================================================

println("\n--- Step 4: LOD Support Intervals ---\n")

# Calculate 1.5-LOD support interval for main peak
interval = lod_support_interval(im_result.positions, im_result.lod, drop=1.5)

println("  Peak: $(round(interval.peak_position, digits=1)) cM")
println("  1.5-LOD interval: $(round(interval.left_position, digits=1)) - $(round(interval.right_position, digits=1)) cM")
println("  Interval width: $(round(interval.interval_width, digits=1)) cM")

# =============================================================================
# Step 5: Composite Interval Mapping
# =============================================================================

println("\n--- Step 5: Composite Interval Mapping ---\n")

# Run CIM with automatic cofactor selection
cim_result = cim_scan(phenotypes, genotypes, map_positions,
                       design=:backcross, step=2.0, window=10.0)

println("  Selected $(cim_result.n_cofactors) cofactors")
println("  CIM Maximum LOD: $(round(cim_result.max_lod, digits=2))")
println("  CIM Peak position: $(round(cim_result.max_position, digits=1)) cM")

# =============================================================================
# Step 6: Power Analysis
# =============================================================================

println("\n--- Step 6: Power Analysis ---\n")

# Estimate power for our sample size
h2_qtl = 0.1  # 10% variance explained by QTL
power_result = power_analysis(n_individuals, h2_qtl, 0.05)

println("  Sample size: $(n_individuals)")
println("  Assumed QTL heritability: $(h2_qtl)")
println("  Estimated power: $(round(power_result.power * 100, digits=1))%")
println("  Sample size for 80% power: $(power_result.n_for_80_power)")
println("  Sample size for 90% power: $(power_result.n_for_90_power)")

# =============================================================================
# Step 7: Effect Size Estimation
# =============================================================================

println("\n--- Step 7: Effect Size Estimation ---\n")

# Get effect at peak position
if im_result.max_effects !== nothing
    println("  Estimated additive effect: $(round(im_result.max_effects.a, digits=2))")
    println("  True additive effect (QTL 1): $(qtl_effects[1])")
end

# =============================================================================
# Step 8: Summary
# =============================================================================

println("\n" * "=" ^ 60)
println("ANALYSIS SUMMARY")
println("=" ^ 60)

println("\nDetected QTL:")
println("  Method         | Position (cM) | LOD Score")
println("  " * "-" ^ 45)
println("  Single Marker  | $(round(single_marker_results[qtl_positions[1]].position, digits=1)) | $(round(single_marker_results[qtl_positions[1]].lod, digits=2))")
println("  Interval Map   | $(round(im_result.max_position, digits=1)) | $(round(im_result.max_lod, digits=2))")
println("  CIM            | $(round(cim_result.max_position, digits=1)) | $(round(cim_result.max_lod, digits=2))")

println("\nTrue QTL positions: $(qtl_positions)")
println("True QTL effects: $(qtl_effects)")

println("\n✓ Analysis complete!")
