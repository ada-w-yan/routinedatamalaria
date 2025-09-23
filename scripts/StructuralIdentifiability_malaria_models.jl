# StructuralIdentifiability for malaria models

using Pkg
#Pkg.add("StructuralIdentifiability")
Pkg.add(Pkg.PackageSpec(;name="StructuralIdentifiability", version="v0.5.15")) # need to use older version
using StructuralIdentifiability

ode1 = @ODEmodel(
    x1'(t) = -λ*x1(t), # state variable
    y1(t) = λ*x1(t), # outputs
)
assess_identifiability(ode1, known_ic = [x1])

ode2 = @ODEmodel(
    x1'(t) = -(λ + γ)*x1(t), # state variable
    y1(t) = λ*x1(t), # outputs
)
assess_identifiability(ode2, known_ic = [x1])
find_identifiable_functions(ode2, known_ic = [x1])


ode3 = @ODEmodel(
    x1'(t) = -p*λ*x1(t), # state variable
    y1(t) = p*λ*x1(t), # outputs
)
assess_identifiability(ode3,known_ic = [x1])
find_identifiable_functions(ode3,known_ic = [x1])


ode4 = @ODEmodel(
    x1'(t) = -(p*λ + γ)*x1(t), # state variable
    y1(t) = p*λ*x1(t), # outputs
)
assess_identifiability(ode4,known_ic = [x1])
find_identifiable_functions(ode4,known_ic = [x1])


ode5 = @ODEmodel(
    x1'(t) = (1 - p) * τ * x3(t) - (ω + γ) * x1(t), # state variable
    x2'(t) = ω * x1(t) + δ * x4(t) - (λ + γ) * x2(t), # state variable
    x3'(t) = s * λ * x2(t) - (τ + γ) * x3(t), # state variable
    x4'(t) = (1 - s) * λ * x2(t) - (δ + γ) * x4(t), # state variable
    y1(t) = p * τ * x3(t), # outputs
)
assess_identifiability(ode5,known_ic = [x1,x2,x3, x4])
find_identifiable_functions(ode5,known_ic = [x1])
