"""
    heterogeneity(s, field; shells=size(s.mask, 1) ÷ 2)

Split the variability of a cell field of the sphere into a radial part and a
lateral part. Cells are grouped into concentric shells of equal width.

- `radius`, `mean`, `spread`: shell centers, shell means and shell standard deviations.
- `radial`: standard deviation of the shell means (cell-weighted) over the global mean.
- `lateral`: root mean square of the within-shell deviations over the global mean.
- `total`: coefficient of variation over all active cells; `total² = radial² + lateral²`.

A radially symmetric field has `lateral == 0`. Lateral structure is what
must emerge before continents, plumes or ore bodies can be discussed.
"""
function heterogeneity(s::VolumeState, field::AbstractArray; shells::Integer=size(s.mask, 1) ÷ 2)
    size(field) == size(s.mask) || throw(DimensionMismatch("field size"))
    shells >= 1 || throw(ArgumentError("shells must be positive"))
    shell(r) = min(shells, 1 + floor(Int, r * shells))
    count_ = zeros(Int, shells)
    sum_ = zeros(shells)
    for i in eachindex(s.mask)
        s.mask[i] || continue
        k = shell(s.radius[i])
        count_[k] += 1
        sum_[k] += field[i]
    end
    mean = [n > 0 ? t / n : NaN for (t, n) in zip(sum_, count_)]
    square = zeros(shells)
    for i in eachindex(s.mask)
        s.mask[i] || continue
        k = shell(s.radius[i])
        square[k] += (field[i] - mean[k])^2
    end
    cells = sum(count_)
    overall = sum(sum_) / cells
    scale = abs(overall) > 0 ? abs(overall) : 1.0
    filled = count_ .> 0
    spread = [n > 0 ? sqrt(q / n) : NaN for (q, n) in zip(square, count_)]
    radial = sqrt(sum(count_[filled] .* (mean[filled] .- overall) .^ 2) / cells) / scale
    lateral = sqrt(sum(square) / cells) / scale
    (;
        radius=((1:shells) .- 0.5) ./ shells,
        mean,
        spread,
        radial,
        lateral,
        total=hypot(radial, lateral),
    )
end

"Pearson correlation of two cell fields over the active cells (NaN if one is constant)."
function field_correlation(s::VolumeState, a::AbstractArray, b::AbstractArray)
    size(a) == size(b) == size(s.mask) || throw(DimensionMismatch("field size"))
    x = a[s.mask]
    y = b[s.mask]
    x .-= sum(x) / length(x)
    y .-= sum(y) / length(y)
    d = sqrt(sum(abs2, x) * sum(abs2, y))
    d > 0 ? sum(x .* y) / d : NaN
end
