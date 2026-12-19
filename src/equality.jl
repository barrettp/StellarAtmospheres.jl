# Equality by value for the records of the code: the default `==` compares arrays, and so the records that hold them,
# by identity.

"""
    @compare Type...

Define `==`, `isequal` and `hash` for each `Type` from the values of its fields. The three belong together: records that
are equal have the same hash, and so are one key of a `Dict` or `Set`.
"""
macro compare(types...)
    Expr(:block, map(types) do type
        T = esc(type)
        quote
            Base.:(==)(a::$T, b::$T) = all(getfield(a, f) == getfield(b, f) for f in fieldnames($T))
            Base.isequal(a::$T, b::$T) = all(isequal(getfield(a, f), getfield(b, f)) for f in fieldnames($T))
            Base.hash(a::$T, h::UInt) = foldl((h, f) -> hash(getfield(a, f), h), fieldnames($T); init = hash($(QuoteNode(type)), h))
        end
    end...)
end
