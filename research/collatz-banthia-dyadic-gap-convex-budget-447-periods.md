# A shared ternary gap budget for Banthia's 447 periods

This sharpens the [rank-gap shape constraint](https://github.com/eliottcassidy2000/math/commit/35ea5ed9f011535640032cead5f6d21c355ccb27) by charging the *sum* of the disjoint gaps to the width of one band, instead of paying for the longest gap independently on each chain.

On the stated [Banthia cycle inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), among the [447 periods at most 200 quadrillion ordinary steps](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), any actual cycle has at least **41,405,578,313,616 distinct odd sites at or above twice its least site**. For the first four periods the exact necessary lower quotas from this test are:
 
| Ordinary steps | Odd sites outside the minimum band, at least |
|---:|---:|
| 11115567857750527 | 41405578313616 |
| 12365695336011467 | 45700741020056 |
| 13615822814272407 | 49634523938968 |
| 14865950292533347 | 53309150744886 |

These are lower bounds on the outside-band population given a period, not assertions that any of the periods is realizable, or new exclusions on period alone.

## Convex budget
 
A gap chain with l gap vertices has lengths at least 2,2·3,...,2·3^(l-1) consecutively by the 3-adic divisibility argument. Its total length is at least 3^l−1. All chains partition the ordinary gaps inside [m,2m); the sum of all their lengths is therefore <m. With k odd sites and s outside, let n=k-s-1 be the number of in-band gaps, and p=min(n,3s+1) the largest permissible number of chains (the sharper 3e+1 is available if the exits are known). A chain split lowers the sum of these exponential costs. Given n and p, balancing the sizes minimizes the cost, since shifting one gap from a chain of size at least two larger strictly decreases the sum. With n=pq+r, 0≤r<p, any cycle must satisfy

    p(3^q-1)+2r·3^q < m < k/[3(h log 2 - k log 3)].

The final strict inequality uses log(1+1/(3x))<1/(3x), applied at every odd site. The left budget decreases when s increases, by discarding a gap or allowing more chains. This is a joint interval cost, much stronger than merely requiring each gap to fit inside the band by itself. It is analogous to the earlier [dyadic matching bank](https://github.com/eliottcassidy2000/math/commit/93b33c8315e717059cd3909891ca4138b5456ef0): a whole set of disjoint certificates must fit within one height budget.

## Exact V8 replay

The 70-term atanh expansion gives integer lower/upper bounds for each logarithm at denominator S=10^65. The tail bound is 2/(141 d^139(d²−1)), where d=3 for log 2 and d=2 for log 3. The 70 added units account for flooring each summand independently. Paste the linked source CSV in csv; this checks all candidates, not the upstream trajectory computation.

    const S=10n**65n;
    function logInterval(d) {
      let lo=0n;
      for(let j=0n;j<70n;j++) lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
      const den=141n*d**139n*(d*d-1n);
      return [lo,lo+70n+(2n*S+den-1n)/den];
    }
    const [lo2]=logInterval(3n), [,hi3]=logInterval(2n);
    let rows=0,best=null;
    for(const row of csv.trim().split(/\r?\n/).slice(1)){
      const [N,k,h]=row.split(",").map(BigInt);
      const D=h*lo2-k*hi3;
      if(D<=0n || 3n**199n*3n*D<k*S)
        throw Error("increase the cutoff or precision");
      const possible=s=>{
        const n=k-s-1n;
        if(!n)return true;
        const P=3n*s+1n,p=P<n?P:n,q=n/p,r=n%p;
        if(q>200n)return false;
        const F=p*(3n**q-1n)+2n*r*3n**q;
        return 3n*D*F<k*S;
      };
      let low=0n,high=k-1n;
      while(low<high){
        const s=(low+high)>>1n;
        if(possible(s))high=s;else low=s+1n;
      }
      if(best===null||low<best[1])best=[N,low];
      rows++;
    }
    if(rows!==447||best[0]!==11115567857750527n||best[1]!==41405578313616n)
      throw Error("unexpected result");

The guard verifies that q>200 is far beyond the maximum possible m from these rows, preventing huge intermediate BigInts without altering the mathematical test.
