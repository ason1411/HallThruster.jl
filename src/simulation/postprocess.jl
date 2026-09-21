@public time_average, thrust, discharge_current
@public ion_current, electron_current
@public voltage_eff, mass_eff, current_eff, divergence_eff, anode_eff

"""
    $(TYPEDSIGNATURES)
Average a `Solution` over time, starting at time `start_time`.
Return a `Solution` object with a single frame containing the averaged simulation properties
"""
function time_average(sol::Solution, start_time)
    start_time = convert_to_float64(start_time, units(:s))
    start_frame = findfirst(>=(start_time), sol.t)
    return time_average(sol, start_frame)
end

"""
    $(TYPEDSIGNATURES)
Average a `Solution` over time, starting at frame `start_frame`.
Return a `Solution` object with a single frame containing the averaged simulation properties
"""
function time_average(sol::Solution, start_frame::Integer = 1)
    avg_frame = deepcopy(sol.frames[end])
    fields = fieldnames(Frame)

    # Initialize avg to zero
    for f in fields
        avg = getfield(avg_frame, f)
        if f == :anom_variables
            for j in 1:num_anom_variables(sol.config.anom_model)
                avg[j] .= 0.0
            end
        elseif f == :neutrals || f == :excited_states
            for state in values(avg)
                state.n .= 0.0
                state.nu .= 0.0
                state.u .= 0.0
            end
        elseif f == :ions
            for prop in sol.config.propellants
                symbol = prop.gas.formula
                for ion in avg[symbol]
                    ion.n .= 0.0
                    ion.nu .= 0.0
                    ion.u .= 0.0
                end
            end
        elseif f == :photon_emissions
            for emission in avg
                emission.emission_rate .= 0.0
            end
        else
            avg .= 0.0
        end
    end

    # Sum over all timesteps to get average
    tstamps = length(sol.t)
    dt = (tstamps - start_frame + 1)
    for i in start_frame:length(sol.t)
        for f in fields
            avg = getfield(avg_frame, f)
            field = getfield(sol.frames[i], f)
            if f == :anom_variables
                for j in 1:num_anom_variables(sol.config.anom_model)
                    avg[j] .+= field[j] ./ dt
                end
            elseif f == :neutrals || f == :excited_states
                for symbol in keys(avg)
                    avg[symbol].n .+= field[symbol].n ./ dt
                    avg[symbol].nu .+= field[symbol].nu ./ dt
                    avg[symbol].u .+= field[symbol].u ./ dt
                end
            elseif f == :ions
                for prop in sol.config.propellants
                    symbol = prop.gas.formula
                    for (j, ion) in enumerate(avg[symbol])
                        ion.n .+= field[symbol][j].n ./ dt
                        ion.nu .+= field[symbol][j].nu ./ dt
                        ion.u .+= field[symbol][j].u ./ dt
                    end
                end
            elseif f == :photon_emissions
                for (emission_avg, emission) in zip(avg, field)
                    emission_avg.emission_rate .+= emission.emission_rate ./ dt
                end
            else
                avg .+= field ./ dt
            end
        end
    end

    return Solution(
        sol.t[end:end],
        [avg_frame],
        sol.grid,
        sol.config,
        sol.simulation,
        sol.postprocess,
        sol.retcode,
        sol.error,
    )
end

@inline ion_momentum_flux(m, n, nu) = n > 0 ? m * nu^2 / n : 0.0

"""
    $(TYPEDSIGNATURES)
Compute the thrust at a specific frame of a `Solution`.
"""
function thrust(sol::Solution, frame::Integer)
    f = sol.frames[frame]
    left_area = f.channel_area[begin]
    right_area = f.channel_area[end]
    thrust = 0.0

    for ions in values(f.ions)
        for ion in ions
            thrust += right_area * ion_momentum_flux(ion.m, ion.n[end], ion.nu[end])
            thrust -= left_area * ion_momentum_flux(ion.m, ion.n[begin], ion.nu[begin])
        end
    end

    # Multiply by sqrt of divergence efficiency to model loss of ions in radial direction
    if (sol.config.apply_thrust_divergence_correction)
        return thrust * sqrt(divergence_eff(sol, frame))
    else
        return thrust
    end
end

"""
    $(TYPEDSIGNATURES)
Compute the thrust at a each frame of a `Solution`.
"""
thrust(sol::Solution) = [thrust(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the discharge current at a specific frame of a `Solution`.
"""
discharge_current(sol::Solution, frame::Integer) = sol.frames[frame].discharge_current[]

"""
    $(TYPEDSIGNATURES)
Compute the discharge current at a each frame of a `Solution`.
"""
discharge_current(sol::Solution) = [s.discharge_current[] for s in sol.frames]

"""
    $(TYPEDSIGNATURES)
Compute the anode efficiency at a specific frame of a `Solution`.
"""
function anode_eff(sol::Solution, frame::Integer)
    T = thrust(sol, frame)
    current = discharge_current(sol, frame)
    Vd = sol.config.discharge_voltage
    mdot_a = sum(prop.flow_rate_kg_s for prop in sol.config.propellants)
    anode_eff = 0.5 * T^2 / current / Vd / mdot_a
    return anode_eff
end

"""
    $(TYPEDSIGNATURES)
Compute the anode efficiency at each frame of a `Solution`.
"""
anode_eff(sol::Solution) = [anode_eff(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the voltage/acceleration efficiency at a specific frame of a `Solution`.
"""
function voltage_eff(sol::Solution, frame::Integer)
    Vd = sol.config.discharge_voltage
    f = sol.frames[frame]
    ni_end = 0.0
    niV_end = 0.0

    for ion in values(f.ions)
        ui = ion[1].u[end]
        ni = ion[1].n[end]
        ni_end += ni
        niV_end += ni * (0.5 * ion[1].m * ui^2 / e)
    end

    V_accel = niV_end / ni_end
    return V_accel / Vd
end

"""
    $(TYPEDSIGNATURES)
Compute the voltage/acceleration efficiency at each frame of a `Solution`.
"""
voltage_eff(sol::Solution) = [voltage_eff(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the voltage/acceleration efficiency for a specific species at a specific frame.
Introduced by Brabston 2025 https://doi.org/10.2514/1.B39623
"""
function species_voltage_eff(sol::Solution, frame::Integer, species::Symbol)
    Vd = sol.config.discharge_voltage
    f = sol.frames[frame]
    num = 0.0
    den = 0.0

    if haskey(f.ions, species)
        for ion in f.ions[species]
            ui = ion.u[end]
            ni = ion.n[end]
            num += ni * (0.5 * ion.m * ui^2 / e)
            den += ni
        end
    end

    if den == 0.0
        return 0.0
    end

    V_accel = num / den
    return V_accel / Vd
end

# Convenience overload: accept species names as strings
function species_voltage_eff(sol::Solution, frame::Integer, species::AbstractString)
    return species_voltage_eff(sol, frame, Symbol(species))
end

"""
    $(TYPEDSIGNATURES)
Compute the species voltage/acceleration efficiency for each frame and species in the solution.
Introduced by Brabston 2025 https://doi.org/10.2514/1.B39623
"""
species_voltage_eff(sol::Solution) = [species_voltage_eff(sol, frame, spec) for frame in eachindex(sol.frames) for spec in keys(sol.config.propellants)]
"""
    $(TYPEDSIGNATURES)
Compute the species acceleration voltage for a specific species
at a specific frame of a `Solution`.

The acceleration voltage is computed from the density-weighted
ion kinetic energy at the right boundary:

    V_acc = sum(n_i * m_i * u_i^2 / (2e)) / sum(n_i)

where the sum is over all charge states of the specified species.
"""
function species_accel_voltage(
    sol::Solution,
    frame::Integer,
    species::Symbol,
)
    f = sol.frames[frame]

    num = 0.0
    den = 0.0

    if haskey(f.ions, species)
        for ion in f.ions[species]
            ui = ion.u[end]
            ni = ion.n[end]

            num += ni * (0.5 * ion.m * ui^2 / e)
            den += ni
        end
    end

    if den == 0.0
        return 0.0
    end

    return num / den
end

# Convenience overload: accept species names as strings
function species_accel_voltage(
    sol::Solution,
    frame::Integer,
    species::AbstractString,
)
    return species_accel_voltage(
        sol,
        frame,
        Symbol(species),
    )
end
"""
    $(TYPEDSIGNATURES)
Compute the divergence efficiency at a specific frame of a `Solution`.
"""
function divergence_eff(sol::Solution, frame::Integer)
    tanδ = sol.frames[frame].tan_div_angle[end]
    δ = atan(tanδ)
    return cos(δ)^2
end

"""
    $(TYPEDSIGNATURES)
Compute the divergence efficiency at each frame of a `Solution`.
"""
divergence_eff(sol::Solution) = [divergence_eff(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the ion current at a specific frame of a `Solution`.
"""
function ion_current(sol::Solution, frame)
    f = sol.frames[frame]
    return f.ji[end] * f.channel_area[end]
end

"""
    $(TYPEDSIGNATURES)
Compute the ion current at each frame of a `Solution`.
"""
ion_current(sol::Solution) = [ion_current(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the electron current at a specific frame of a `Solution`.
"""
electron_current(sol::Solution, frame) = discharge_current(sol, frame) - ion_current(sol, frame)

"""
    $(TYPEDSIGNATURES)
Compute the electron current at each frame of a `Solution`.
"""
function electron_current(sol::Solution)
    return [electron_current(sol, frame) for frame in eachindex(sol.frames)]
end

"""
    $(TYPEDSIGNATURES)
Compute the current/beam utilization efficiency at a specific frame of a `Solution`.
"""
current_eff(sol::Solution, frame) = ion_current(sol, frame) / discharge_current(sol, frame)

"""
    $(TYPEDSIGNATURES)
Compute the current/beam utilization efficiency at each frame of a `Solution`.
"""
current_eff(sol::Solution) = [current_eff(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the mass utilization efficiency at a specific frame of a `Solution`.
"""
function mass_eff(sol::Solution, frame)
    mass_eff = 0.0
    f = sol.frames[frame]
    right_area = f.channel_area[end]
    mdot = sum(prop.flow_rate_kg_s for prop in sol.config.propellants)
    mdot_i = 0.0

    for ions in values(f.ions)
        for ion in ions
            mdot_i += ion.m * ion.nu[end] * right_area
        end
    end

    return mdot_i / mdot
end

"""
    $(TYPEDSIGNATURES)
Compute the mass utilization efficiency at each frame of a `Solution`.
"""
mass_eff(sol::Solution) = [mass_eff(sol, frame) for frame in eachindex(sol.frames)]

"""
    $(TYPEDSIGNATURES)
Compute the species mass utilization efficiency at a specific frame of a `Solution`.
Introduced by Brabston 2025 https://doi.org/10.2514/1.B39623
"""
function species_mass_eff(sol::Solution, frame, species::Symbol)
    mass_eff = 0.0
    f = sol.frames[frame]
    right_area = f.channel_area[end]
    # compute species mass flow at exit: neutrals + ions of this species
    mdot_i = 0.0
    neutral_mdot = 0.0

    if haskey(f.ions, species)
        for ion in f.ions[species]
            mdot_i += ion.m * ion.nu[end] * right_area
        end
    end

    if haskey(f.neutrals, species)
        neutral = f.neutrals[species]
        neutral_mdot = neutral.m * neutral.nu[end] * right_area
    end

    mdot = neutral_mdot + mdot_i
    if mdot == 0.0
        return 0.0
    end

    return mdot_i / mdot
end

# Convenience overload: accept species names as strings
function species_mass_eff(sol::Solution, frame, species::AbstractString)
    return species_mass_eff(sol, frame, Symbol(species))
end

"""
    $(TYPEDSIGNATURES)
Compute the species mass utilization efficiency at each frame of a `Solution`.
Introduced by Brabston 2025 https://doi.org/10.2514/1.B39623
"""
species_mass_eff(sol::Solution) = [species_mass_eff(sol, frame, spec) for frame in eachindex(sol.frames) for spec in keys(sol.config.propellants)]

"""
    $(TYPEDSIGNATURES)

Compute the electrical current of a species at a specific frame and
grid point of a `Solution`.

The current is computed from the local ion density, ion velocity,
charge state, and channel area:

    I = Z * e * nu * A

where `Z*e` is the ion charge in coulombs, `nu` is the number flux in [1/m^2*s], and `A` is the local channel/plume
area in m².

For species with multiple charge states, the current contributions
from all ion charge states are summed.

Arguments
---------
sol
    HallThruster solution.
frame
    Frame index in `sol.frames`.
gridpoint
    Grid-point index.
species
    Species symbol.

Returns
-------
Float64
    Species current in amperes at the specified grid point.
"""
function species_current(
    sol::Solution,
    frame,
    gridpoint::Integer,
    species::Symbol,
)
    f = sol.frames[frame]

    haskey(f.ions, species) || return 0.0

    area = f.channel_area[gridpoint]

    current = 0.0

    for ion in f.ions[species]
        # Replace `ion.q` with the actual charge field name used by the
        # HallThruster Ion type if different.
        Z = ion.Z

        current += Z * e * ion.nu[gridpoint] * area
    end

    return current
end

# Convenience overload: species names as strings
function species_current(
    sol::Solution,
    frame,
    gridpoint::Integer,
    species::AbstractString,
)
    return species_current(
        sol,
        frame,
        gridpoint,
        Symbol(species),
    )
end