# Single-runner winding torsion is unbounded at exactly 1/16

At the **fixed** radius 1/16, for every integer t≥1 take CRT registers

    P=40t−3,   L=32t−2.

The bad-time matrix of **one unit speed** has full column rank and Smith diagonal

    L−1 unit factors and one factor 3t.

In particular every prime, with arbitrarily high exponent, occurs at exactly 1/16. Unlike the [near-sixteenth construction](https://github.com/eliottcassidy2000/math/blob/348fce345c347c52bb0ae1592130fcd2e9a0da8f/research/lonely-runner-crt-arbitrary-odd-torsion-near-sixteenth.md), no radius adjustment is needed. Unlike the [many-factor joined construction](https://github.com/eliottcassidy2000/math/blob/94868be49d55c2d66a36a60a1ec0f74e31441a04/research/lonely-runner-fixed-radius-crt-orbit-torsion-disjoint-rows.md), this produces one large factor with just one mask. It does not claim every possible order off the multiples-of-three family.

## Exact interval lengths

The registers are coprime because P−L=8t−1 and L−4(8t−1)=2. Multiplication by a unit speed just permutes the axes. Translate the centered bad window to [0,W−1] (also just relabels the axes). The width at exactly 1/16 is

    W=2 floor((PL−1)/16)+1 = 4tP−10t+1.

Rows have length 4t for start labels 0≤r<R and 4t−1 for R≤r<P, where R=W−(4t−1)P=30t−2=L−2t. In physical column coordinates the row for start r uses step P modulo L. Circular differentiation along that step has endpoint edge r→r+P·length modulo L, weighted by the uncompressed row length. The [endpoint winding rule](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md) gives one unit per forest edge and a final factor equal to the positive gcd of signed cycle windings (signed total length divided by L).

## Contract the high band, keeping its potential

The length-4t edges step by −2t modulo L. For core labels 2t≤r<R they descend by 2t; each base x in [0,2t−1] has one outgoing edge to the otherwise terminal label R+x. Thus the edges form a forest of 2t components labeled by x. Take potential zero at each base; the potential at core r=x+2tj is −4tj and the potential at top R+x is 4t. It increases by exactly the row length along every high edge.

The low edges have length 4t−1 and step −(10t−1) modulo L. The first 2t low rows start at the top labels R+x and end at 20t−1+x inside the core, so project to the whole cycle x→x−1 modulo 2t. The rest start, modulo L, at core labels s=x+2tj with 0≤s≤8t−2 and end at s+22t−1, also in the core. These project to the same quotient arcs. Their effective lengths agree with the corresponding first 2t low edges: original length plus source potential minus target potential equals

    48t−1 for x≠0,
    44t−1 for x=0.

In particular parallel quotient arcs create no additional winding. The sole basic cyclic winding is

    [(2t−1)(48t−1)+(44t−1)]/L = 3t.

The quotient cycle connects every component. Its cycle generator gives exactly the positive winding gcd 3t, so the original graph is connected and yields the claimed Smith list. This is an example where compressing rows to the quotient cycle **without** the carried potentials would give the wrong factor.

## Exact check

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(a,n)=>(a%n+n)%n;
function get(P,L){let inv=1;while(inv*P%L!==1)inv++;const K=Math.floor((P*L-1)/16),G=Array.from({length:L},()=>[]);let counts={};for(let r=0;r<P;r++){let a=Math.ceil((-K-r)/P),b=Math.floor((K-r)/P),q=b-a+1;if(q<=0)continue;let s=mod(inv*r+a,L),t=(s+q)%L;G[s].push([t,q]);G[t].push([s,-q]);counts[q]=(counts[q]??0)+1;}
 const v=Array(L).fill(null);let h=0;
 for(let i=0;i<L;i++)if(v[i]===null){v[i]=0;let A=[i];for(const x of A)for(const [y,k] of G[x])if(v[y]===null){v[y]=v[x]+k;A.push(y);}else h=gcd(h,(v[x]+k-v[y])/L);}
 return {h,counts};
}

for(let t=1;t<=256;t++){
 const P=40*t-3,L=32*t-2;
 const {h,counts}=get(P,L);
 if(gcd(P,L)!==1||h!==3*t||
    counts[4*t]!==30*t-2||counts[4*t-1]!==10*t-1)throw Error(String(t));
}
```

This is exact arithmetic of the single-runner clock tensor; it is not a statement about covers by all sixteen runners.
