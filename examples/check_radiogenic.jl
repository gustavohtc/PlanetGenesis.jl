using PlanetGenesis, TOML
function check_radiogenic()
    c = load_config("configurations/symmetric.toml")
    params = TOML.parsefile("configurations/radiogenic.toml")
    s = initialize_volume(c)
    r = conduction_reference(c)
    m = sum(s.metal)
    h = thermal_content(s, c)
    q = loss = err = 0.0
    for i in 1:(c.steps)
        result = step_radiogenic!(
            s, r, c; initial_power=params["initial_power"], half_life=params["half_life"]
        )
        @assert iszero(result.rms)
        @assert s.temperature == r.temperature && s.metal == r.metal
        q += result.radioactive
        loss += result.loss
        err = max(err, abs(thermal_content(s, c) - h + loss - q) / h)
        @assert err < 1e-9 && abs(sum(s.metal) / m - 1) < 1e-9
    end
    lambda = log(2) / params["half_life"]
    analytical =
        (count(s.mask) - m) * params["initial_power"] * (-expm1(-lambda * c.steps)) / lambda
    @assert isapprox(q, analytical; rtol=1e-10)
    println((steps=c.steps, max_heat_error=err, source_error=abs(q / analytical - 1), rms=0.0))
end
check_radiogenic()
