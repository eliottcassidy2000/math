# Rule 30: adjacent late dyadic halves cancel a growing edge strip

This is about the public single-cell initial condition. Let $u_t(i)$ be its bits, $L=1+X+X^{-1}$ act by shifts over F₂, and $S_t(i)=u_t(i)u_t(i+1)$. Thus the update is $u_{t+1}=Lu_t+S_t$. The earlier [edge-source Cartier clock](https://github.com/eliottcassidy2000/abstract-structures/blob/a5344eda4c2f5f91d0df304e50499b3367e2593f/abstract-concepts/rule30-edge-source-dyadic-cartier-clock.md) integrates fixed strips from time zero and can alternate with dyadic exponent. Starting at the halfway cut gives a different result: the strip contribution is eventually constant, with a useful bound that lets the strip widen.

For $N=2^k$ and $0\le W\le k-1$, let $E_W(N)$ be the contribution at site 0 at time $2N$ from just those sources at times $N\le s<2N$ situated at $i=\pm(s-j)$, $0\le j\le W$. Then

$$E_W(N)=E_W(2N).$$

Writing $J_W(N)$ for the late-half contribution from the remaining (interior) sites, one gets the exact identity

$$u_{4N}(0)+u_N(0)=J_W(N)+J_W(2N).$$

One can take $W=k-1$: the two successive dyadic half-window parities cancel the same strip of logarithmically increasing width without assuming anything about center periodicity.

## Why the two contributions agree

1. A source at $s=N+r,\ i=\varepsilon(s-j)$ can reach the center at time $2N+\delta$ only if $h=j+\delta-1-2r\ge0$. For read site $I$, replace $h$ by $h+\varepsilon I$, provided the edge remains farther from the origin than $I$. Thus only finitely many times immediately after the midpoint can contribute. Its coefficient, read from the corresponding edge of the symmetric kernel, is $[z^h](1+z+z^2)^{N+\delta-1-r}$. Whenever $0\le h<N$, characteristic-two Frobenius makes this exactly $[z^h](1+z+z^2)^{\delta-1-r}$, where negative powers denote formal power series. For $\delta=I=0$ and $W\le k-1$ these conditions hold automatically. The same argument proves fixed-$W$ eventual constancy for arbitrary fixed $\delta,I$.
2. From the right edge, bit $j$ is updated by XORing a function of the earlier bits into itself. Since bit zero is fixed, the first $j+1$ bits are purely periodic with period dividing $2^j$. At the left edge the $j$-th bit is updated by a map on two states whose rule is determined by the earlier bits. Once those bits repeat with period dividing $2^{j-1}$, the map over one such period is constant or is a permutation. Inductively the first $j+1$ bits have transient at most $2^j-1$ and period dividing $2^j$: add at most $2^{j-1}$ to the previous transient, and at most double the period. The sources through distance $W$ require edge bits through $W+1$ because of the adjacent cell. Since $N$ and $2N$ are both multiples of $2^{W+1}$ beyond that transient, the required source bits at $N+r$ and $2N+r$ coincide. Multiply by the identical kernel coefficients from step 1.
3. On the entire late half, Duhamel's identity adds the inherited term $L^N u_N$. At the center this is $u_N(-N)+u_N(0)+u_N(N)=u_N(0)$ since $L^N=1+X^N+X^{-N}$ and both outer bits are 1. Do the same for the next dyadic half and add the two identities. The middle center read and the edge bank cancel separately.

## Replay

The standalone JavaScript below compares the formula with direct propagation of masked real source terms at 3,087 combinations of cut, read site, offset, and width. For $I=\delta=0$, width labels 0 through 8 give 000110001 at each tested cut 32 through 1024. At cut 16 they give 000110011: a reminder not to assume the finite strip has already stabilized at a cut outside the proven range. The output is an edge contribution, not the center word.

```js
function computed(){
const max=1024,O=2050, lim=1n<<BigInt(O);let board=lim;let rows=[board];for(let s=1;s<=2*max+11;s++){board=(board<<1n)^(board|(board>>1n));rows.push(board)}
const bit=(z,i)=>Number((z>>BigInt(O+i))&1n);
const source=(s,i)=>bit(rows[s],i)&bit(rows[s],i+1);
const Qpow=(e,w)=>{let q=1n,mask=(1n<<BigInt(w+1))-1n;const step=x=>(x^(x<<1n)^(x<<2n))&mask;while(e>0){q=step(q);e--}while(e<0){let v=q;q=0n;for(let j=0;j<=w;j++){let b=(v>>BigInt(j))&1n;q^=b<<BigInt(j);v^=b<<BigInt(j+1);v^=b<<BigInt(j+2)}e++}return q};
let nchecks=0,samples=[];
for(let N of [16,32,64,128,256,512,1024])for(let d=-3;d<=3;d++)for(let I=-3;I<=3;I++)for(let w=0;w<=8;w++){
let top=2*N+d,a=0,b=0;
for(let r=0;r<=(w+d+Math.abs(I)-1)/2;r++){let s=N+r,e=d-1-r,q=Qpow(e,w+d+Math.abs(I)), S=rows[s]&(rows[s]>>1n);
for(let j=0;j<=w;j++)for(let eps of [-1,1]){let h=j+d-1-2*r+eps*I;if(h>=0)a^=source(s,eps*(s-j))*Number((q>>BigInt(h))&1n);}
}
let v=0n;
for(let s=N;s<top;s++){
 let rr=0n;
 if(s-N<=(w+d+Math.abs(I)-1)/2)for(let j=0;j<=w;j++)for(let eps of [-1,1]){
 let x=eps*(s-j);if(source(s,x))rr^=1n<<BigInt(O+x);
 }
 v=v^(v<<1n)^(v>>1n)^rr;
}
b=bit(v,I);if(a!==b)throw Error([N,d,I,w,a,b]);nchecks++;if(d===0&&I===0)samples.push([N,w,a]);
}
return {nchecks,samples}
}
console.log(computed())
```

## What is still needed

An infinitely often change in the deep-interior parity on a family of reads that any eventual period would identify could obstruct a proposed center period. This note only factors out the edge strip; it supplies neither that change nor the nonperiodicity or bias result for [the full center](https://rule30prize.org/). The Gilbreath comparison is the exact staggered Rule 90 parity evolution; the absolute-value integer boundary has no such implication from this source cancellation.
