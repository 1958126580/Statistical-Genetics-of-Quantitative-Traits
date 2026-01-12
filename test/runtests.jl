# =============================================================================
# QuantitativeGenetics.jl - Comprehensive Test Suite
# Testing all 14 chapters of Wu, Ma & Casella (2007)
# =============================================================================

using Test
using QuantitativeGenetics
using Statistics
using LinearAlgebra
using Random

Random.seed!(42)

@testset "QuantitativeGenetics.jl Complete Test Suite" begin

    # =========================================================================
    # Chapter 1: Basic Genetics Tests
    # =========================================================================
    @testset "Chapter 1: Basic Genetics" begin
        
        @testset "1.1 Allele and Genotype Frequencies" begin
            # Create test genotype matrix: 3 individuals, 2 markers
            geno = [0 1; 1 2; 2 0]
            
            freqs = calculate_allele_frequencies(geno)
            @test length(freqs) == 2
            @test freqs[1] ≈ 0.5 atol=1e-10
            @test freqs[2] ≈ 0.5 atol=1e-10
            
            # Genotype frequencies
            geno_single = [0, 0, 1, 1, 2]
            gfreq = calculate_genotype_frequencies(geno_single)
            @test gfreq.AA ≈ 0.4 atol=1e-10
            @test gfreq.Aa ≈ 0.4 atol=1e-10
            @test gfreq.aa ≈ 0.2 atol=1e-10
        end
        
        @testset "1.2 Hardy-Weinberg Equilibrium" begin
            # Perfect HWE
            exp_result = hardy_weinberg_expected(25, 50, 25)
            @test exp_result.exp_AA ≈ 25.0 atol=1e-10
            
            # Chi-square test - perfect equilibrium
            chisq_result = hardy_weinberg_chisq(25, 50, 25)
            @test chisq_result.statistic ≈ 0.0 atol=1e-10
            @test chisq_result.p_value > 0.99
            
            # Chi-square test - deviation from HWE
            chisq_dev = hardy_weinberg_chisq(40, 20, 40)
            @test chisq_dev.statistic > 0.0
            @test chisq_dev.p_value < 0.05
            
            # Exact test
            exact_result = hardy_weinberg_exact(10, 20, 10)
            @test exact_result.p_value > 0.0
            @test exact_result.p_value <= 1.0
            
            # Unified test interface
            test_result = hardy_weinberg_test(25, 50, 25)
            @test haskey(test_result, :p_value)
        end
        
        @testset "1.3 Inbreeding Coefficient" begin
            F_hwe = inbreeding_coefficient(25, 50, 25)
            @test F_hwe ≈ 0.0 atol=1e-10
            
            F_excess = inbreeding_coefficient(40, 20, 40)
            @test F_excess > 0.0
            
            F_hetero = inbreeding_coefficient(10, 80, 10)
            @test F_hetero < 0.0
        end
        
        @testset "1.4 Genotypic Values" begin
            μ, a, d = 100.0, 10.0, 2.0
            
            G_QQ = genotypic_value(0, μ, a, d)
            G_Qq = genotypic_value(1, μ, a, d)
            G_qq = genotypic_value(2, μ, a, d)
            
            @test G_QQ ≈ 110.0
            @test G_Qq ≈ 102.0
            @test G_qq ≈ 90.0
            
            a_calc = additive_effect(G_QQ, G_qq)
            @test a_calc ≈ 10.0
            
            d_calc = dominance_effect(G_QQ, G_Qq, G_qq)
            @test d_calc ≈ 2.0
        end
        
        @testset "1.5 Variance Partitioning" begin
            p, a, d = 0.5, 10.0, 5.0
            
            var_result = partition_genetic_variance(p, a, d)
            @test var_result.Va ≈ 50.0 atol=1e-10
            @test var_result.Vd ≈ 6.25 atol=1e-10
            
            f2_var = f2_genetic_variance(a, d)
            @test f2_var.Va ≈ a^2 / 2
            @test f2_var.Vd ≈ d^2 / 4
        end
        
        @testset "1.6 Heritability" begin
            H2 = broad_sense_heritability(60.0, 100.0)
            @test H2 ≈ 0.6
            
            h2 = narrow_sense_heritability(40.0, 100.0)
            @test h2 ≈ 0.4
            
            parents = [10.0, 12.0, 14.0, 16.0, 18.0]
            offspring = [11.0, 12.5, 13.5, 15.5, 17.0]
            
            h2_reg = estimate_heritability_regression(parents, offspring)
            @test h2_reg.heritability >= 0.0
            @test h2_reg.heritability <= 1.5  # Can exceed 1 with noise
            
            R = selection_response(0.5, 10.0)
            @test R ≈ 5.0
        end
        
        @testset "1.7 Gene Number Estimation" begin
            cw = castle_wright_estimator(120.0, 80.0, 10.0, 30.0)
            @test cw.n_genes ≈ 10.0
            @test cw.range ≈ 40.0
        end
    end

    # =========================================================================
    # Chapter 2: Statistical Methods Tests
    # =========================================================================
    @testset "Chapter 2: Statistics" begin
        
        @testset "2.1 Likelihood Functions" begin
            ll_binom = log_likelihood_binomial(10, 5, 0.5)
            @test ll_binom < 0.0
            
            counts = [25, 50, 25]
            probs = [0.25, 0.5, 0.25]
            ll_multi = log_likelihood_multinomial(counts, probs)
            @test ll_multi < 0.0
        end
        
        @testset "2.2 Hypothesis Testing" begin
            lrt_result = likelihood_ratio_test(-100.0, -95.0, 1)
            @test lrt_result[1] ≈ 10.0
            @test lrt_result[2] < 0.01
            
            observed = [25, 50, 25]
            expected = [25.0, 50.0, 25.0]
            chisq_result = chi_square_test(observed, expected)
            @test chisq_result[1] ≈ 0.0 atol=1e-10
        end
        
        @testset "2.3 Model Selection" begin
            aic_val = aic(-100.0, 3)
            @test aic_val ≈ 206.0
            
            bic_val = bic(-100.0, 3, 100)
            @test bic_val > 0.0
        end
    end

    # =========================================================================
    # Chapters 3-7: Linkage Analysis Tests
    # =========================================================================
    @testset "Chapters 3-7: Linkage Analysis" begin
        
        @testset "3.1 Map Functions" begin
            @test haldane(0.0) ≈ 0.0 atol=1e-10
            @test haldane(0.1) ≈ 11.157 atol=0.01
            
            @test kosambi(0.0) ≈ 0.0 atol=1e-10
            @test kosambi(0.1) > haldane(0.1)
            
            @test inverse_haldane(haldane(0.1)) ≈ 0.1 atol=1e-6
            @test inverse_kosambi(kosambi(0.1)) ≈ 0.1 atol=1e-6
        end
        
        @testset "3.2 Segregation Testing" begin
            observed = [24, 52, 24]
            result = test_mendelian_segregation(observed, [1, 2, 1])
            @test result.p_value > 0.05
            
            bc_result = test_segregation_ratio(48, 52, 0.5)
            @test bc_result.p_value > 0.05
        end
        
        @testset "3.3 Two-Point Analysis" begin
            r_hat = estimate_recombination_mle(10, 100)
            @test r_hat.r_hat ≈ 0.1
            @test r_hat.se > 0.0
            
            lod = lod_score_two_point(10, 100, 0.1)
            @test lod > 0.0
            
            lod_null = lod_score_two_point(50, 100, 0.5)
            @test lod_null ≈ 0.0 atol=1e-10
        end
        
        @testset "3.4 EM for Recombination" begin
            # Two-marker genotypes for EM test
            geno = rand(0:1, 50, 2)
            result = estimate_rf_em(geno, design=:backcross)
            @test result.r_hat >= 0.0
            @test result.r_hat <= 0.5
        end
        
        @testset "3.5 Map Construction" begin
            n_ind, n_markers = 100, 5
            geno = rand(0:1, n_ind, n_markers)
            
            pairwise = calculate_pairwise_rf(geno)
            @test size(pairwise.rf_matrix) == (n_markers, n_markers)
            @test all(pairwise.rf_matrix .>= 0.0)
            @test all(pairwise.rf_matrix .<= 0.5)
            
            groups = identify_linkage_groups(pairwise.rf_matrix, pairwise.lod_matrix,
                                             rf_threshold=0.45, lod_threshold=0.0)
            @test length(groups) >= 1
        end
    end

    # =========================================================================
    # Chapters 8-11: QTL Mapping Tests
    # =========================================================================
    @testset "Chapters 8-11: QTL Mapping" begin
        
        @testset "8.1 Single Marker Analysis" begin
            n = 100
            genotypes = rand(0:1, n)
            phenotypes = 10.0 .+ 5.0 .* genotypes .+ randn(n) .* 2.0
            
            result = single_marker_analysis(phenotypes, genotypes)
            @test result.f_stat > 0.0
            @test result.p_value < 0.01
            @test result.lod > 0.0
        end
        
        @testset "10.1 Conditional Probabilities" begin
            left_marker = [0, 0, 1, 1, 0]
            right_marker = [0, 1, 0, 1, 0]
            
            probs = calculate_conditional_probabilities(left_marker, right_marker, 
                                                         0.1, 0.1, design=:backcross)
            @test size(probs) == (5, 2)
            @test all(sum(probs, dims=2) .≈ 1.0)
        end
        
        @testset "10.2 Haley-Knott Regression" begin
            n = 100
            probs = hcat(rand(n) .> 0.5, rand(n) .> 0.5)
            probs = probs ./ sum(probs, dims=2)
            
            phenotypes = 10.0 .+ 3.0 .* probs[:, 1] .+ randn(n)
            
            result = haley_knott_regression(phenotypes, probs)
            @test result.lod >= 0.0
            @test haskey(result, :effects)
        end
        
        @testset "11.1 EM Algorithm for QTL" begin
            n = 50
            probs = hcat(fill(0.7, n), fill(0.3, n))
            phenotypes = randn(n) .* 2.0 .+ 10.0
            
            result = em_qtl_backcross(phenotypes, probs)
            @test length(result.mu) == 2
            @test result.sigma > 0.0
        end
        
        @testset "11.2 LOD Support Interval" begin
            positions = collect(0.0:1.0:50.0)
            lod = [5.0 - 0.1 * abs(p - 25.0) for p in positions]
            
            interval = lod_support_interval(positions, lod, drop=1.5)
            @test interval.peak_position ≈ 25.0
            @test interval.left_position < 25.0
            @test interval.right_position > 25.0
        end
    end

    # =========================================================================
    # Chapter 12: Threshold and Precision Tests
    # =========================================================================
    @testset "Chapter 12: Threshold and Precision" begin
        
        @testset "12.1 Power Analysis" begin
            power_result = power_analysis(200, 0.1, 0.05)
            @test power_result.power >= 0.0
            @test power_result.power <= 1.0
            @test power_result.n_for_80_power > 0
            @test power_result.n_for_90_power > power_result.n_for_80_power
        end
        
        @testset "12.2 LOD Drop Interval" begin
            positions = collect(0.0:0.5:30.0)
            lod = 4.0 .* exp.(-0.1 .* (positions .- 15.0).^2)
            
            result = lod_drop_interval(positions, lod, drop=1.5)
            @test result.peak_position ≈ 15.0 atol=0.5
            @test result.interval_width > 0.0
        end
    end

    # =========================================================================
    # Chapter 13: Composite Interval Mapping Tests
    # =========================================================================
    @testset "Chapter 13: Composite Interval Mapping" begin
        
        @testset "13.1 Cofactor Selection" begin
            n = 100
            n_markers = 20
            genotypes = rand(0:1, n, n_markers)
            phenotypes = randn(n) .* 5.0 .+ 50.0
            phenotypes .+= 3.0 .* genotypes[:, 5]
            
            cofactors = forward_cofactor_selection(phenotypes, genotypes)
            @test isa(cofactors, Vector{Int})
        end
    end

    # =========================================================================
    # Chapter 14: Outbred Pedigree Tests
    # =========================================================================
    @testset "Chapter 14: Outbred Pedigrees" begin
        
        @testset "14.1 Pedigree Construction" begin
            ids = ["A", "B", "C", "D"]
            sires = ["", "", "A", "A"]
            dams = ["", "", "B", "B"]
            
            ped = build_pedigree(ids, sires, dams)
            @test length(ped.ids) == 4
        end
        
        @testset "14.2 Kinship Matrix" begin
            ids = ["S", "D", "O1", "O2"]
            sires = ["", "", "S", "S"]
            dams = ["", "", "D", "D"]
            
            ped = build_pedigree(ids, sires, dams)
            K = calculate_kinship_matrix(ped)
            
            @test size(K) == (4, 4)
            @test all(diag(K) .>= 0.5)
            @test K[3, 4] ≈ K[4, 3]
            @test K[3, 4] ≈ 0.25
        end
        
        @testset "14.3 Haseman-Elston Regression" begin
            n = 50
            ibd = zeros(n, n)
            for i in 1:2:20
                ibd[i, i+1] = 0.5
                ibd[i+1, i] = 0.5
            end
            
            phenotypes = randn(n) .* 10.0 .+ 100.0
            
            result = haseman_elston_regression(phenotypes, ibd)
            @test haskey(result, :slope)
            @test haskey(result, :p_value)
        end
    end

    # =========================================================================
    # Utility Functions Tests
    # =========================================================================
    @testset "Utility Functions" begin
        @test logit(0.5) ≈ 0.0
        @test inv_logit(0.0) ≈ 0.5
        @test inv_logit(logit(0.3)) ≈ 0.3 atol=1e-10
        
        @test safe_log(1.0) ≈ 0.0
        @test safe_log(0.0) > -Inf
        
        @test safe_exp(1.0) ≈ exp(1.0)
        @test safe_exp(1000.0) < Inf
        
        probs = [1.0, 2.0, 3.0]
        normalized = normalize_probs(probs)
        @test sum(normalized) ≈ 1.0
        
        @test check_convergence(1.0, 1.0001, 0.001) == true
        @test check_convergence(1.0, 1.01, 0.001) == false
    end

    # =========================================================================
    # Validation Functions Tests
    # =========================================================================
    @testset "Validation Functions" begin
        # Genotype validation
        geno = rand(0:2, 50, 10)
        result = validate_genotypes(geno)
        @test result.valid == true
        @test result.n_individuals == 50
        @test result.n_markers == 10
        
        # Phenotype validation
        pheno = randn(100) .* 10 .+ 50
        result = validate_phenotypes(pheno)
        @test result.valid == true
        @test result.n_total == 100
        @test result.n_missing == 0
    end

end  # End of complete test suite

println("\n✓ All tests completed!")
