# =============================================================================
# Linkage Mapping Example
# Demonstrates linkage analysis and map construction
# =============================================================================

using QuantitativeGenetics
using Random
using Statistics

println("=" ^ 60)
println("QuantitativeGenetics.jl - Linkage Mapping Example")
println("=" ^ 60)

Random.seed!(123)

# =============================================================================
# 1. Map Functions
# =============================================================================

println("\n--- 1. Map Functions ---\n")

# Compare different map functions
r_values = [0.01, 0.05, 0.10, 0.20, 0.30, 0.40]

println("Recombination Fraction to Map Distance (cM):")
println("  r      | Haldane | Kosambi | Morgan")
println("  " * "-" ^ 40)

for r in r_values
    d_haldane = haldane(r)
    d_kosambi = kosambi(r)
    d_morgan = morgan(r)
    println("  $(lpad(r, 4)) | $(lpad(round(d_haldane, digits=2), 7)) | $(lpad(round(d_kosambi, digits=2), 7)) | $(lpad(round(d_morgan, digits=2), 6))")
end

# Inverse map functions
println("\nMap Distance (cM) to Recombination Fraction:")
d_values = [1.0, 5.0, 10.0, 20.0, 30.0, 50.0]

println("  d (cM) | Haldane | Kosambi")
println("  " * "-" ^ 30)

for d in d_values
    r_haldane = inverse_haldane(d)
    r_kosambi = inverse_kosambi(d)
    println("  $(lpad(Int(d), 5)) | $(lpad(round(r_haldane, digits=4), 7)) | $(lpad(round(r_kosambi, digits=4), 7))")
end

# =============================================================================
# 2. Mendelian Segregation Testing
# =============================================================================

println("\n--- 2. Mendelian Segregation Testing ---\n")

# Test 3:1 ratio (F2 dominant marker)
observed_31 = [78, 22]
result_31 = test_segregation_ratio(78, 22, 0.75)
println("Test 3:1 ratio (78:22):")
println("  Observed ratio: $(round(78/100, digits=2))")
println("  Expected ratio: 0.75")
println("  Chi-square: $(round(result_31.statistic, digits=3))")
println("  P-value: $(round(result_31.p_value, digits=3))")

# Test 1:2:1 ratio (F2 codominant marker)
observed_121 = [26, 48, 26]
result_121 = test_mendelian_segregation(observed_121, [1, 2, 1])
println("\nTest 1:2:1 ratio (26:48:26):")
println("  Chi-square: $(round(result_121.statistic, digits=3))")
println("  P-value: $(round(result_121.p_value, digits=3))")

# =============================================================================
# 3. Two-Point Linkage Analysis
# =============================================================================

println("\n--- 3. Two-Point Linkage Analysis ---\n")

# Simulate linked markers
n_ind = 100
true_r = 0.15

# Generate genotypes for two linked markers
marker1 = rand(0:1, n_ind)
marker2 = similar(marker1)
for i in 1:n_ind
    if rand() < true_r
        marker2[i] = 1 - marker1[i]  # Recombinant
    else
        marker2[i] = marker1[i]  # Non-recombinant
    end
end

# Count recombinants
counts = count_recombinants(marker1, marker2, design=:backcross)
println("Recombinant counts:")
println("  Non-recombinants: $(counts.n_nonrecombinant)")
println("  Recombinants: $(counts.n_recombinant)")
println("  Total: $(counts.n_total)")

# Estimate recombination fraction
rf_result = estimate_recombination_mle(counts.n_recombinant, counts.n_total)
println("\nRecombination Fraction Estimate:")
println("  True r: $true_r")
println("  Estimated r: $(round(rf_result.r_hat, digits=3))")
println("  Standard Error: $(round(rf_result.se, digits=4))")
println("  95% CI: [$(round(rf_result.ci_lower, digits=3)), $(round(rf_result.ci_upper, digits=3))]")

# LOD score
lod = lod_score_two_point(counts.n_recombinant, counts.n_total, rf_result.r_hat)
println("\nLOD Score:")
println("  LOD at r = $(round(rf_result.r_hat, digits=3)): $(round(lod, digits=2))")
println("  Evidence for linkage: $(lod > 3 ? "Yes (LOD > 3)" : "Suggestive")")

# =============================================================================
# 4. Linkage Group Identification
# =============================================================================

println("\n--- 4. Linkage Group Identification ---\n")

# Generate multi-marker genotype data
n_markers = 20
n_ind = 150

# Create two linkage groups
genotypes = zeros(Int, n_ind, n_markers)

# Group 1: Markers 1-10 (linked)
for i in 1:n_ind
    base = rand(0:1)
    for j in 1:10
        if j == 1
            genotypes[i, j] = base
        else
            if rand() < 0.1  # 10% recombination
                genotypes[i, j] = 1 - genotypes[i, j-1]
            else
                genotypes[i, j] = genotypes[i, j-1]
            end
        end
    end
end

# Group 2: Markers 11-20 (linked, but independent of group 1)
for i in 1:n_ind
    base = rand(0:1)
    for j in 11:20
        if j == 11
            genotypes[i, j] = base
        else
            if rand() < 0.1
                genotypes[i, j] = 1 - genotypes[i, j-1]
            else
                genotypes[i, j] = genotypes[i, j-1]
            end
        end
    end
end

# Calculate pairwise RF
pairwise = calculate_pairwise_rf(genotypes, design=:backcross)
println("Pairwise RF matrix calculated: $(size(pairwise.rf_matrix))")

# Identify linkage groups
groups = identify_linkage_groups(pairwise.rf_matrix, pairwise.lod_matrix,
                                  rf_threshold=0.35, lod_threshold=1.0)

println("Linkage Groups Identified: $(length(groups))")
for (i, g) in enumerate(groups)
    println("  Group $i: Markers $(g)")
end

# =============================================================================
# 5. Map Construction
# =============================================================================

println("\n--- 5. Map Construction ---\n")

# Build genetic map
genetic_map = build_genetic_map(genotypes, design=:backcross,
                                 rf_threshold=0.35, lod_threshold=1.0)

println("Genetic Map Constructed:")
println("  Number of linkage groups: $(genetic_map.n_linkage_groups)")

for lg in genetic_map.linkage_groups
    println("\n  Linkage Group $(lg.linkage_group):")
    println("    Markers: $(length(lg.markers))")
    if haskey(lg, :total_length)
        println("    Total length: $(round(lg.total_length, digits=1)) cM")
    end
    println("    Marker order: $(lg.markers[1:min(5, length(lg.markers))])...")
end

# =============================================================================
# 6. LOD Threshold
# =============================================================================

println("\n--- 6. Significance Thresholds ---\n")

# Calculate LOD thresholds at different significance levels
for alpha in [0.05, 0.01, 0.001]
    threshold = lod_threshold(alpha)
    println("  LOD threshold at α = $alpha: $(round(threshold, digits=2))")
end

println("\nTraditional Thresholds:")
println("  LOD = 3.0: Suggestive linkage")
println("  LOD = 3.0: Significant linkage (sparse map)")
println("  LOD = 4.4: Significant linkage (dense map)")

println("\n✓ Linkage mapping example complete!")
