# Two mixed phases: exact minima and all eight five-prime witnesses

This extends the [width-eleven two-phase construction](https://github.com/eliottcassidy2000/math/blob/37b9de0842c2966e95d497867ab14d80d2bf59ae/research/euler-gilbreath-mixed-orientation-phase-curvature.md). At odd width n, our charts have half-offset s i±c b_i, positive odd c<s, b_0=0, with one equal bond and all other transitions flips. Global dilation means c divides s. Two phase classes may cover different charts; each chart must be covered at least once.

| Width | Least drift, free odd curvature (s,c) | Least drift, global odd dilation (s,c) |
|---:|---|---|
| 5 | (12,3) | (12,3) |
| 7 | (18,3) | (18,3) |
| 9 | (30,9) | (45,3) |
| 11 | (45,3) | (45,3) |
| 13 | (105,27) | (840,21) |

Within each minimum drift the table uses the least available curvature. At width 13 the arithmetic price of global dilation is exactly eightfold. The banks attaining these minima may be obtained by CRT from the cutoff pairs in the replay.

### Actual five-prime bank

At the sharp (12,3) all eight signed charts occur as genuine consecutive primes with just **two** phases through 13. Bond numbers start at zero. Each window's precise offsets are 2(12i+e b_i), with e=±3.

| Sign | Equal bond | First prime | Phase mod 30030 |
|---|---:|---:|---:|
| − | 0 | 180840967 | 307 |
| − | 1 | 2357356381 | 1381 |
| − | 2 | 881261761 | 1381 |
| − | 3 | 3239277421 | 1381 |
| + | 0 | 9225456547 | 307 |
| + | 1 | 3734831407 | 307 |
| + | 2 | 554775601 | 1381 |
| + | 3 | 6864619141 | 1381 |

The third row in physical half-gap units is 30 or 03 (normalized 10 or 01). The common data are start phases, not selected residues at all positions. No actual prime bank is asserted for the larger widths.

### Two cuts suffice for the local optimization

For one sign, each interior bit depends on whether the seam falls before or after its site; it changes at most once. Thus the union of offset sets over a contiguous seam interval is already the union from its endpoints. Also the seam set allowed by any one phase is an interval: each forbidden bit at a position imposes a prefix or suffix constraint. This is exactly the [interval closure](https://github.com/eliottcassidy2000/math/blob/87b527707788857fbc56b8ce24257f1c14c1fdac/research/gauss-gilbreath-common-phase-seam-interval-frontier.md). If two phases cover a sign's line, assign a prefix to one and a suffix to the other; an empty piece is allowed. Apply this separately for both signs. Relabel phases so phase A takes the negative prefix, and test whether A takes the positive prefix or suffix. Hence there are only two cut positions and one relative-order bit, rather than a search over arbitrary CRT phase banks.

For each proposed grouping the endpoint charts determine the allowed residues at every prime. CRT gives independent lifts exactly when both groups have a surviving phase at every prime. A group's offset union lies in the full union of size at most 3(n−1), so larger primes are irrelevant. For n≥7, the first seam has zero bits at indices 0,1,3,5, exhausting classes mod 3 unless 3 divides the drift. At n=5 the replay tests every drift starting at 2 without that restriction.

```js
const run=(n,cap)=>{
 const N=n-1, prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;};
 const P=Array.from({length:3*N-2},(_,i)=>i+3).filter(prime);
 const Q=[];for(let e of [-1,1])for(let h=0;h<N;h++){let b=0,u=[0];for(let i=1;i<n;i++){if(i-1!==h)b^=1;u.push(e*b);}Q.push(u);}
 const cache=P.map(()=>new Map);
 function local(j,s,c){const p=P[j],key=(s%p)*p+c%p;let a=cache[j].get(key);if(a)return a;
 const F=(1n<<BigInt(p))-1n; a=Q.map(z=>z.reduce((r,b,i)=>r&~(1n<<BigInt((p-(2*(s*i+c*b)%p+p)%p)%p)),F));cache[j].set(key,a);return a;}
 function test(s,c){const ps=P.map((_,j)=>local(j,s,c));for(let h=0;h<=N;h++)for(let k=0;k<=N;k++)for(let rev=0;rev<2;rev++){
 const A=[],B=[];if(h) A.push(0,h-1);if(h<N)B.push(h,N-1);
 const C=rev?B:A,D=rev?A:B;if(k)C.push(N,N+k-1);if(k<N)D.push(N+k,2*N-1);
 if(!A.length||!B.length)continue;
 if(ps.every(x=>A.reduce((u,j)=>u&x[j],-1n)&&B.reduce((u,j)=>u&x[j],-1n)))return {h,k,rev,A,B};
 }return null;}
 let first={};for(let s=n===5?2:3;s<=cap;s+=n===5?1:3){for(let c=1;c<s;c+=2){if(first.free&&s%c!==0)continue;

 const z=test(s,c);if(!z)continue;
 first.free??={s,c,z};if(s%c===0){first.global={s,c,z};return first;}}}return first;
};
for(const [n,s,c,S,C] of [[5,12,3,12,3],[7,18,3,18,3],[9,30,9,45,3],[11,45,3,45,3],[13,105,27,840,21]]){
 const z=run(n,S);
 if(z.free?.s!==s||z.free.c!==c||z.global?.s!==S||z.global.c!==C)throw Error("frontier");
}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [e,h,phase,root] of [[-3,0,307,180840967],[-3,1,1381,2357356381],[-3,2,1381,881261761],[-3,3,1381,3239277421],[3,0,307,9225456547],[3,1,307,3734831407],[3,2,1381,554775601],[3,3,1381,6864619141]]){
 let b=0,a=[0];for(let i=1;i<=4;i++){if(i-1!==h)b^=1;a.push(2*(12*i+e*b));}
 const got=Array.from({length:a[4]+1},(_,i)=>i).filter(i=>prime(root+i));
 if(got.join()!==a.join()||root%30030!==phase)throw Error("prime witness");
 let y=got.map(x=>x/2);
 for(let d=0;d<3;d++)y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 if(y.join("")!==["30","03","30","03"][h])throw Error("literal row");
}
```

These are finite affine-carrier results, not a proof of the leading Gilbreath wall.
