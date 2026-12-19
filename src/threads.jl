"""
    tforeach(f, n; ntasks = Threads.nthreads(), scratch = identity)

Calls `f(i, s)` for every `i ∈ 1:n`, claimed dynamically from a shared counter
by `min(ntasks, n)` tasks, so that uneven units of work balance out.

Task `k ∈ 1:ntasks` makes its own `s = scratch(k)` once, on its own thread,
before it claims any work: per-task buffers, or with the default `identity`,
the task's number, to index buffers made beforehand. With one task, everything
runs on the calling task.
"""
function tforeach(
        f::F, n::Integer; ntasks::Integer = Threads.nthreads(), scratch::S = identity
    ) where {F, S}
    n ≤ 0 && return nothing
    nt = clamp(ntasks, 1, n)
    if nt == 1
        s = scratch(1)
        for i in 1:n
            f(i, s)
        end
    else
        next = Threads.Atomic{Int}(1)
        @sync for k in 1:nt
            Threads.@spawn claim!(f, scratch(k), next, n)
        end
    end
    return nothing
end

function claim!(f::F, s, next, n) where {F}
    while (i = Threads.atomic_add!(next, 1)) ≤ n
        f(i, s)
    end
    return nothing
end
