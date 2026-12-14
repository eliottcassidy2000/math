# Adaptive noisy mixed counts: exact last-digit price and a sharp two-digit example

The [mixed-count model](https://github.com/eliottcassidy2000/abstract-structures/blob/fd88946c82333114420d89ea0a1590d24d2f6252/abstract-concepts/tate-mixed-count-fixed-adaptive-query-bank.md) reads the common-prefix length with a chosen address among q^L addresses. All full-prefix centers are available. Truncations and constant counts are no more informative. Suppose s answers can be arbitrary wrong counts and e are announced erasures. The [fixed-bank multicover](https://github.com/eliottcassidy2000/abstract-structures/commit/a86554af04ed20131f045e73eb45d50ff3462e89) gives 45 counts for one lie in the level-625 example q=5,L=2. The exact **adaptive** budget for the same example is 13, or 14 with one erasure in addition.

## One digit, with arbitrary remaining budgets

With d≥2 currently feasible candidates and remaining lie allowances \(b_1,\ldots,b_d\) (not necessarily equal), the exact number of singleton probes is
\[
                     \sum_{i=1}^d(b_i+1)-1.
\]
At d≤1 no probes are needed. The upper bound follows by querying any surviving candidate: each answer decreases the total token count \(\sum_i(b_i+1)\) by at least one while at least two candidates survive, and the true one always retains a token. For the lower bound, answer no while there are more than two candidates. This burns exactly one token of the tested candidate, and can remove at most one candidate. Once two remain, a query on either surviving candidate lets the adversary burn one token, reducing both candidates to one token apiece before using the final separating reply. Queries of already eliminated candidates give the adversary a common outcome at no cost. An answer outside the truthful output alphabet burns one token from everyone, so it cannot be harder than a legal-alphabet reply.

In particular depth one with q initially equally feasible digits costs \(q(s+1)-1\). This improves on the fixed-bank price \(q(s+1)-1\) by zero when e=0 and L=1; the advantage at two digits comes from not probing every sibling block. Erasures cost exactly e extra whenever the initial state contains at least two candidates: repeat erased queries for the upper bound, and erase the first e replies for the lower bound, leaving the untouched original problem and lie budget.

## General lower bound

With L≥1 and q≥2, force an untouched last-digit sibling block by spending q−1 truthful adversarial replies at each of the first L−1 levels. At the current prefix, a probe into a live child can be answered differently at the next digit, excluding just that child and preserving each remaining child's entire suffix. Probes outside the current prefix, or into an excluded child, can be answered consistently without any exclusions. Once one child remains, recurse. Thus at least \((L-1)(q-1)\) queries precede a fresh last digit, with the full lie budget unspent. The one-digit bound then gives
\[
                 (q-1)L+qs+e.
\]
It is exact for s=0 and for L=1. The computation below also proves exactness for the 25-address example with one lie, and checks several other small cases. It does not claim this lower bound is achieved for arbitrary L and s.

## Exact finite minimax

A state is a remaining-budget vector on all addresses; -1 means excluded. For a candidate query and a reply, debit precisely the addresses whose truthful reply differs. A state is won at horizon h if some center has all reply states won at h−1, stopping with at most one live address. Starting horizon at the analytic lower bound is safe. Full-length replies dominate truncated ones even with lies: an arbitrary reply after truncation can be lifted to a full reply, spending at most one lie, and the algorithm can simulate the truncation. It suffices to test the truthful alphabet since any unrecognized reply yields a coordinatewise smaller budget vector than every recognized reply.

    function optimum(q,L,s,limit) {
      const N=q**L;
      const a=Array.from({length:N},(_,i)=>
        Array.from({length:L},(_,j)=>Math.floor(i/q**j)%q));
      const rows=a.map(x=>a.map(y=>{
        let i=0; while(i<L && x[i]===y[i]) ++i;
        return i;
      }));
      const memo=new Map();
      function win(a,h) {
        if(a.filter(x=>x>=0).length<=1) return true;
        if(h===0) return false;
        const key=h+"|"+a.join(",");
        if(memo.has(key)) return memo.get(key);
        for(const row of rows) {
          let ok=true;
          for(let reply=0;reply<=L;++reply) {
            const b=a.map((x,i)=>Math.max(-1,x-(row[i]!==reply)));
            if(!win(b,h-1)) {ok=false;break;}
          }
          if(ok) {memo.set(key,true);return true;}
        }
        memo.set(key,false);return false;
      }
      for(let h=(q-1)*L+q*s;h<=limit;++h)
        if(win(Array(N).fill(s),h)) return h;
      return null;
    }
    for (const [q,L,s,w] of [
      [2,2,1,4],[2,3,1,5],[2,4,1,6],[3,2,1,7],[3,3,1,9],
      [5,2,1,13],[3,2,2,10],[2,3,2,7]
    ]) if(optimum(q,L,s,w)!==w) throw Error("unexpected minimax");

For the level-625 packet the four exact budgets (none, one erasure, one lie, both) are 8,9,13,14 adaptively versus 20,25,45,50 fixed. This is the last-digit equality/prefix experiment, not a Paley sign query or a claim about actual prime gaps.
