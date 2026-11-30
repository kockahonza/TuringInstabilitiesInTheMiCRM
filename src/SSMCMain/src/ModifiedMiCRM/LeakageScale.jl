module LeakageScale
using Printf

e(x) = 1 / (1 + exp(x))
l(x) = 1 - e(x)
ltox(l) = log(l / (1 - l))
etox(e) = -log(e / (1 - e))

exticks(es; fmt="%.2f") = (etox.(es), [Printf.format(Printf.Format(fmt), e) for e in es])
lxticks(ls; fmt="%.2f") = (ltox.(ls), [Printf.format(Printf.Format(fmt), l) for l in ls])

"""
`n` minor ticks between each pair of major ticks `ls`, spaced linearly in leakage.
"""
lxminorticks(ls, n=9) = [ltox(x) for (lo, hi) in zip(ls[1:(end-1)], ls[2:end])
                         for x in range(lo, hi, n + 2)[2:(end-1)]]
exminorticks(es, n=9) = lxminorticks(1 .- es, n)

function lxrange(lmin, lmax, n)
    l.(range(ltox(lmin), ltox(lmax), n))
end
lxrange(deltal, n) = lxrange(deltal, 1 - deltal, n)

end
export LeakageScale
