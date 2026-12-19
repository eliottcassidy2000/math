# Rule 30: when the first right-wing period break reaches the center read

For the public singleton Rule 30 orbit, the [dyadic wing cancellation](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md) and the [wider asymmetric strip](https://github.com/eliottcassidy2000/math/blob/8663fec96fe61ec1396658d56ff77fa35964835b/research/fermat-rule30-asymmetric-dyadic-edge-strip-bounds.md) give safe cuts. Here is an exact rule at the **first** marked right-wing period break, not just a guaranteed safe width.

Write r_j(t)=u_t(t−j), and let p_j be the least joint period of r_0,…,r_j. Fix N=2^k and let d be the first j with p_j>N. Let E_W(N) count mod 2 only the right-wing sources up to inward distance W at times N,…,2N−1, propagated to the center at time 2N by the linear trinomial. If d≤N then

    E_W(N)+E_W(2N) = 0        for W<d,
    E_d(N)+E_d(2N) = d mod 2.

Thus an odd first period break is exactly the first visible break in this right-wing read. If d is even and d+1≤N, put c=1 if p_(d+1)=4N and c=0 otherwise. Then

    E_(d+1)(N)+E_(d+1)(2N) = c + 1 + (d/2 mod 2)   over F₂.

In particular an even first period break can remain invisible for one or two of these initial marked widths.

## Proof

From the triangular rule r_j(t+1)=r_j(t) XOR (r_(j−1)(t) OR r_(j−2)(t)), the joint period either stays unchanged or doubles. At the first break d we have p_(d−1)=N and p_d=2N, and r_d(t+N)=1+r_d(t). All lower bits agree at N+r and 2N+r. The right source at depth j is their product r_j r_(j−1), so at j=d the source difference is exactly r_(d−1)(r). The causal condition from the dyadic strip formula is 2r≤d−1. The seed has r_(d−1)(r)=0 if d−1>2r, and equals 1 if d−1=2r (the opposite edge of the original cone). Equality occurs just for odd d and then the trinomial edge coefficient is 1. This proves the first assertions.

Now let d be even and look at source j=d+1. At 0≤r<d/2, r_d(r)=r_(d+1)(r)=0 by the original cone. Comparing times r and N+r, the change of the bit r_(d+1) has successive XOR increments 1+r_(d−1)(r)=1 throughout that range: compare the two ORs with the r_d input flipped and the r_(d−1) input fixed. Consequently the source difference between N+r and 2N+r equals a+(r mod 2), where a=r_(d+1)(N) is a fixed bit. At r=d/2, r_d(r)=1, hence r_d(N+r)=0 and r_d(2N+r)=1. The other factor at 2N+r is then exactly c: it agrees with its value zero at r unless this next bit doubles the joint period again. No other times reach the center.

Let Q=1+z+z². The common coefficient at time offset r is [z^(d−2r)]Q^(−1−r). Summing these coefficients over all r through d/2 gives [z^d]1/(Q+z²)=1. The last coefficient is 1, so the contribution of a over the earlier times is zero. Summing over odd r instead gives [z^d] z²/(Q²+z⁴)=[z^d] z²/(1+z²)=1, since d is even and at least 2. Removing the last coefficient leaves 1+(d/2 mod 2), as claimed. The bounds d≤N and d+1≤N are enough for the Frobenius truncation used in the strip formula.

## Replay

The replay constructs the actual wing words by the triangular recurrence, then evaluates their dyadic source coefficients. It checks 317 widths through the first break and five even-break next widths; the odd-break visible pairs (k,d) include (4,7), (6,15), (9,25), and (15,39).

```js
let older=new Uint8Array(1), last=Uint8Array.of(1), p=1, exponents=[0],bits=[last];
for(let j=1;j<=40;j++){
 const inc=t=>last[t%last.length]|older[t%older.length];
 let parity=0;for(let t=0;t<p;t++)parity^=inc(t);
 const q=parity?2*p:p, now=new Uint8Array(q);
 for(let t=0;t<q-1;t++)now[t+1]=now[t]^inc(t);
 if((now[q-1]^inc(q-1))!==0)throw Error("period");
 older=last;last=now;p=q;bits.push(now);exponents.push(Math.log2(p));
}
const get=(j,t)=>j<0?0:bits[j][t%bits[j].length];
function edge(N,W){
 const mask=(1n<<BigInt(W+1))-1n;
 let q=1n, value=0;
 function div(v){let a=0n;for(let j=0;j<=W;j++){const b=(v>>BigInt(j))&1n;a^=b<<BigInt(j);v^=b<<BigInt(j+1);v^=b<<BigInt(j+2);}return a&mask;}
 for(let r=0;2*r<W;r++){q=div(q);for(let j=2*r+1;j<=W;j++)value^=(get(j,N+r)&get(j-1,N+r))*Number((q>>BigInt(j-1-2*r))&1n);}
 return value;
}
let tests=0,visible=[];
for(let k=3;k<=15;k++){const N=2**k,d=exponents.findIndex(e=>e>k);if(d<0||d>N)continue;
 for(let j=0;j<d;j++){if((edge(N,j)^edge(2*N,j))!==0)throw Error([k,j]);tests++;}
 if((edge(N,d)^edge(2*N,d))!==(d%2))throw Error([k,d]);tests++;
 if(d%2)visible.push([k,d]);
}

let even=[];for(let k=3;k<=14;k++){const N=2**k,d=exponents.findIndex(e=>e>k);if(d<0||d+1>N||d%2||d+1>=bits.length)continue;
 const b=(exponents[d+1]>k+1?1:0)^1^((d/2)%2);
 const a=edge(N,d+1)^edge(2*N,d+1);if(a!==b)throw Error([k,d,a,b]);even.push([k,d,b]);}

console.log({tests,visible,even});
```

These are right-wing contributions only. Neither a nonzero wing value nor a zero wing value decides the parity of the uncontrolled interior or settles the center-column prize.
