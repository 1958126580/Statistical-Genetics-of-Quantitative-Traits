# =============================================================================
# Map Construction Module  
# Chapter 3: Linkage Analysis and Map Construction
# Reference: Wu, Ma & Casella (2007) Statistical Genetics of Quantitative Traits
# =============================================================================

module MapConstruction

using Statistics
using LinearAlgebra
using Random

export calculate_pairwise_rf, identify_linkage_groups, 
       order_markers_seriation, ripple_order,
       build_genetic_map, optimize_map_order

# =============================================================================
# Section 3.6: Map Construction Algorithms
# =============================================================================

"""
    calculate_pairwise_rf(genotypes::Matrix{Int}; design::Symbol=:backcross)

Calculate pairwise recombination fractions and LOD scores for all marker pairs.

# Arguments
- `genotypes`: Matrix of genotypes (individuals × markers)
- `design`: :backcross or :f2

# Returns
Named tuple: (rf_matrix, lod_matrix, marker_names)
"""
function calculate_pairwise_rf(genotypes::Matrix{Int}; 
                                design::Symbol=:backcross,
                                min_lod::Float64=0.0)
    n_ind, n_markers = size(genotypes)
    
    rf_matrix = fill(0.5, n_markers, n_markers)
    lod_matrix = zeros(n_markers, n_markers)
    
    for i in 1:n_markers
        for j in (i+1):n_markers
            # Count recombinants between markers i and j
            n_recomb = 0
            n_total = 0
            
            for k in 1:n_ind
                gi, gj = genotypes[k, i], genotypes[k, j]
                
                # Skip missing data
                if gi < 0 || gj < 0
                    continue
                end
                
                n_total += 1
                
                if design == :backcross
                    if gi != gj
                        n_recomb += 1
                    end
                elseif design == :f2
                    # Simplified for codominant F2
                    if gi != gj
                        n_recomb += 1
                    end
                end
            end
            
            if n_total > 0
                r = n_recomb / n_total
                r = min(r, 0.4999)  # Cap at just below 0.5
                
                rf_matrix[i, j] = r
                rf_matrix[j, i] = r
                
                # Calculate LOD
                if r > 0 && r < 0.5
                    n_nonrecomb = n_total - n_recomb
                    ll_r = n_recomb * log(r) + n_nonrecomb * log(1 - r)
                    ll_null = n_total * log(0.5)
                    lod = (ll_r - ll_null) / log(10)
                    lod_matrix[i, j] = lod
                    lod_matrix[j, i] = lod
                end
            end
        end
    end
    
    return (rf_matrix=rf_matrix, lod_matrix=lod_matrix)
end

"""
    identify_linkage_groups(rf_matrix::Matrix{Float64}, lod_matrix::Matrix{Float64};
                             rf_threshold::Float64=0.35, lod_threshold::Float64=3.0)

Identify linkage groups from pairwise recombination data.

# Mathematical Background
Two markers belong to the same linkage group if:
1. RF between them is < threshold (typically 0.35-0.40)
2. LOD score is > threshold (typically 3.0)

Uses transitive closure to group markers.

# Returns
Vector of vectors, each containing marker indices in a linkage group
"""
function identify_linkage_groups(rf_matrix::Matrix{Float64}, lod_matrix::Matrix{Float64};
                                  rf_threshold::Float64=0.35, lod_threshold::Float64=3.0)
    n_markers = size(rf_matrix, 1)
    
    # Build adjacency matrix
    adjacency = falses(n_markers, n_markers)
    for i in 1:n_markers
        for j in (i+1):n_markers
            if rf_matrix[i, j] < rf_threshold && lod_matrix[i, j] > lod_threshold
                adjacency[i, j] = true
                adjacency[j, i] = true
            end
        end
        adjacency[i, i] = true
    end
    
    # Find connected components using BFS
    visited = falses(n_markers)
    linkage_groups = Vector{Vector{Int}}()
    
    for start in 1:n_markers
        if visited[start]
            continue
        end
        
        # BFS from this marker
        group = Int[]
        queue = [start]
        
        while !isempty(queue)
            current = popfirst!(queue)
            if visited[current]
                continue
            end
            
            visited[current] = true
            push!(group, current)
            
            # Add connected neighbors
            for neighbor in 1:n_markers
                if adjacency[current, neighbor] && !visited[neighbor]
                    push!(queue, neighbor)
                end
            end
        end
        
        if !isempty(group)
            push!(linkage_groups, sort(group))
        end
    end
    
    # Sort linkage groups by size (largest first)
    sort!(linkage_groups, by=length, rev=true)
    
    return linkage_groups
end

"""
    order_markers_seriation(rf_matrix::Matrix{Float64}, markers::Vector{Int})

Order markers within a linkage group using seriation algorithm.

# Mathematical Background
Seriation finds an ordering that minimizes the sum of adjacent distances.
Uses a greedy nearest-neighbor algorithm followed by 2-opt improvement.

# Arguments
- `rf_matrix`: Full RF matrix
- `markers`: Indices of markers in this linkage group

# Returns
Ordered vector of marker indices
"""
function order_markers_seriation(rf_matrix::Matrix{Float64}, markers::Vector{Int})
    n = length(markers)
    
    if n <= 2
        return markers
    end
    
    # Extract submatrix for this linkage group
    rf_sub = rf_matrix[markers, markers]
    
    # Greedy nearest neighbor starting from each marker
    best_order = collect(1:n)
    best_cost = Inf
    
    for start in 1:n
        order = greedy_nn_order(rf_sub, start)
        cost = calculate_order_cost(rf_sub, order)
        
        if cost < best_cost
            best_cost = cost
            best_order = order
        end
    end
    
    # 2-opt improvement
    improved = true
    while improved
        improved = false
        for i in 1:(n-1)
            for j in (i+1):n
                new_order = two_opt_swap(best_order, i, j)
                new_cost = calculate_order_cost(rf_sub, new_order)
                
                if new_cost < best_cost - 1e-10
                    best_order = new_order
                    best_cost = new_cost
                    improved = true
                end
            end
        end
    end
    
    # Map back to original marker indices
    return markers[best_order]
end

"""
    greedy_nn_order(rf_matrix::Matrix{Float64}, start::Int)

Greedy nearest-neighbor ordering algorithm.
"""
function greedy_nn_order(rf_matrix::Matrix{Float64}, start::Int)
    n = size(rf_matrix, 1)
    order = [start]
    remaining = Set(setdiff(1:n, [start]))
    
    while !isempty(remaining)
        current = order[end]
        nearest = 0
        min_dist = Inf
        
        for candidate in remaining
            dist = rf_matrix[current, candidate]
            if dist < min_dist
                min_dist = dist
                nearest = candidate
            end
        end
        
        push!(order, nearest)
        delete!(remaining, nearest)
    end
    
    return order
end

"""
    calculate_order_cost(rf_matrix::Matrix{Float64}, order::Vector{Int})

Calculate total map length for a given marker order.
"""
function calculate_order_cost(rf_matrix::Matrix{Float64}, order::Vector{Int})
    cost = 0.0
    for i in 1:(length(order)-1)
        cost += rf_matrix[order[i], order[i+1]]
    end
    return cost
end

"""
    two_opt_swap(order::Vector{Int}, i::Int, j::Int)

Perform 2-opt swap: reverse segment between positions i and j.
"""
function two_opt_swap(order::Vector{Int}, i::Int, j::Int)
    new_order = copy(order)
    new_order[i:j] = reverse(order[i:j])
    return new_order
end

"""
    ripple_order(markers::Vector{Int}, rf_matrix::Matrix{Float64}; window::Int=3)

Verify and improve marker order using ripple algorithm.

# Mathematical Background
Ripple examines all permutations within a sliding window and keeps
the order that minimizes local map distance.

# Arguments
- `window`: Size of sliding window (default 3)

# Returns
Improved marker order
"""
function ripple_order(markers::Vector{Int}, rf_matrix::Matrix{Float64}; window::Int=3)
    n = length(markers)
    
    if n <= window
        # Try all permutations
        best_order = markers
        best_cost = calculate_order_cost(rf_matrix[markers, markers], collect(1:n))
        
        for perm in permutations(1:n)
            cost = calculate_order_cost(rf_matrix[markers, markers], perm)
            if cost < best_cost
                best_cost = cost
                best_order = markers[perm]
            end
        end
        
        return best_order
    end
    
    current_order = copy(markers)
    
    # Slide window across the map
    for start in 1:(n-window+1)
        window_idx = start:(start+window-1)
        window_markers = current_order[window_idx]
        
        # Find indices in RF matrix
        rf_sub = rf_matrix[window_markers, window_markers]
        
        # Try all permutations of window
        best_local_order = collect(1:window)
        best_local_cost = calculate_order_cost(rf_sub, best_local_order)
        
        for perm in permutations(1:window)
            cost = calculate_order_cost(rf_sub, collect(perm))
            if cost < best_local_cost
                best_local_cost = cost
                best_local_order = collect(perm)
            end
        end
        
        # Update order
        current_order[window_idx] = window_markers[best_local_order]
    end
    
    return current_order
end

"""
    permutations(v::AbstractVector)

Generate all permutations of a vector.
"""
function permutations(v::AbstractVector)
    n = length(v)
    if n == 0
        return [Int[]]
    elseif n == 1
        return [v]
    end
    
    result = Vector{Vector{eltype(v)}}()
    for i in 1:n
        rest = [v[1:i-1]; v[i+1:n]]
        for p in permutations(rest)
            push!(result, [v[i]; p])
        end
    end
    return result
end

"""
    build_genetic_map(genotypes::Matrix{Int}; 
                       design::Symbol=:backcross,
                       map_function::Function=haldane,
                       rf_threshold::Float64=0.35,
                       lod_threshold::Float64=3.0)

Build a complete genetic map from genotype data.

# Pipeline
1. Calculate pairwise RF and LOD
2. Identify linkage groups
3. Order markers within each group
4. Calculate map distances

# Returns
Named tuple with complete map information
"""
function build_genetic_map(genotypes::Matrix{Int}; 
                            design::Symbol=:backcross,
                            map_function::Function=x -> -50*log(1-2x), # Haldane
                            rf_threshold::Float64=0.35,
                            lod_threshold::Float64=3.0)
    n_ind, n_markers = size(genotypes)
    
    # Step 1: Calculate pairwise RF
    pairwise = calculate_pairwise_rf(genotypes, design=design)
    
    # Step 2: Identify linkage groups
    linkage_groups = identify_linkage_groups(pairwise.rf_matrix, pairwise.lod_matrix,
                                              rf_threshold=rf_threshold,
                                              lod_threshold=lod_threshold)
    
    # Step 3 & 4: Order markers and calculate distances for each group
    maps = []
    
    for (lg_idx, lg_markers) in enumerate(linkage_groups)
        if length(lg_markers) == 1
            # Single marker linkage group
            push!(maps, (linkage_group=lg_idx, 
                        markers=lg_markers, 
                        positions=[0.0],
                        rf_adjacent=Float64[]))
            continue
        end
        
        # Order markers
        ordered = order_markers_seriation(pairwise.rf_matrix, lg_markers)
        
        # Ripple to verify
        ordered = ripple_order(ordered, pairwise.rf_matrix, window=min(3, length(ordered)))
        
        # Calculate cumulative map positions
        positions = [0.0]
        rf_adjacent = Float64[]
        
        for i in 2:length(ordered)
            r = pairwise.rf_matrix[ordered[i-1], ordered[i]]
            push!(rf_adjacent, r)
            
            # Convert to cM
            if r >= 0.5
                d = 50.0  # Cap at 50 cM for r ≈ 0.5
            else
                d = map_function(r)
            end
            
            push!(positions, positions[end] + d)
        end
        
        push!(maps, (linkage_group=lg_idx, 
                    markers=ordered, 
                    positions=positions,
                    rf_adjacent=rf_adjacent,
                    total_length=positions[end]))
    end
    
    return (linkage_groups=maps, 
            pairwise_rf=pairwise.rf_matrix,
            pairwise_lod=pairwise.lod_matrix,
            n_markers=n_markers,
            n_linkage_groups=length(maps))
end

end # module MapConstruction
