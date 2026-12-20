# Exact capped reset for a shifted prime-2 wall interval

[Littlewood's prefix law](https://github.com/eliottcassidy2000/math/blob/2f656cf7beec84609c622e69c505ed6d5f11d33c/research/littlewood-gilbreath-prime-two-controlled-reset-time-and-charge.md) begins with possible states [0,H−1] for f_b(y)=max(y−b,b−y−1), with any controlled integer 0≤b≤r. An actual prefix replay can instead leave a shifted interval [a,a+H−1]. The optimal continuation from any such interval has a closed form.

Set t₀=ceil(a/r) for r≥1 and T(h)=max(h−r,ceil(h/2)). The least number of controlled steps sending the whole interval to 0 is
```
t₀ + iterations of T to send max(a+H−t₀ r,ceil(H/2)) to 1.
```
The same word minimizes total symbol charge, exactly a+H−1.

For a>0, use b=r until the first t₀−1 translations are done. At t₀ the lower endpoint is at most r. If the current interval is [l,u], choose b=min(r,floor((l+u+1)/2)). This reaches a prefix with upper endpoint max(a+H−1−t₀r,floor((H−1)/2)). From that moment use Littlewood's greedy prefix strategy. At a=0 there is no preliminary step.

To prove no delay can help, consider any competing word at its first nontranslation attempt, meaning its first symbol b at least the current lower endpoint. It occurs at time t≥t₀, and its width is at least
```
max(a+H−tr,ceil(H/2)).
```
If b is inside the interval or one above it, the image begins at zero. Its top cannot drop by more than tr from the original top, and a fold keeps at least half of its H states. If b is even larger, reflection keeps width H, which also meets the bound. Before the first attempt the width stays H. Meanwhile the greedy prefix at time t₀ starts with width given by this same bound at t₀. By induction using T and the fact its width never exceeds H, at time t it has width at most the bound at t (or it has already reset). Any interval of a given width needs at least the Littlewood number of remaining steps, since every fold loses at most r possible states and at most half. A prefix reaches that universal width bound and actually ends at zero. Thus the early prefix and the stated time are optimal. A word with no nontranslation step cannot reset a positive-offset interval.

Charge lower bound follows by following the original largest state, which can fall by at most b per symbol. The greedy word keeps its top on the branch y−b at every step, including the first fold, so its total charge is exactly that initial top. Exhaustive breadth-first search on all interval states verified 5,520 cases (0≤a≤22, 1≤H≤24, 1≤r≤10) against the stated time. This is a controllability result for the stated recurrence; it makes no assertion that the requisite suffix occurs on the neighboring prime column.
