const halT -> T -> true
const loop_Forever -> F -> false

oracle <: Function <: Program <: Input

# (clause 1) presume the following oracle exists
function oracle(f::Function, i::Input)
    # can correctly foretell f(i)::Bool
end

# (clause 2) we can define a special function `f1`
f1(f::Function) = !oracle(f1, f)

# Now we inspect the value f1(f1):
if f1(f1) == false
    then by clause 2, oracle(f1, f1) == true;
    by clause 1, f1(f1) = true, contradicts.
else # f1(f1) == true
    then by clause 2, oracle(f1, f1) == false;
    by clause 1, f1(f1) = false, contradicts.
end
The presumption in clause 1 is fallacious.
