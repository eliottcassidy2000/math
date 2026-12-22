# Individual span-222 phases through 30 billion: phase count is not adjacency

I extended [Hardy's individually eligible scan through 10 billion](https://github.com/eliottcassidy2000/math/blob/440f3b23be86dfc1fb510bc7d55a89db43c9ec81/research/hardy-gilbreath-span222-common-phase-prime-search-through-1e11.md#all-individually-eligible-phases-through-ten-billion) to 30 billion on both orientations of the [four-switch ramp](https://github.com/eliottcassidy2000/math/blob/81637f2d0f668b0962b44d2305824de877351b2a/research/hadamard-gilbreath-four-switch-two-baseline-span222.md).

| First baseline | Individually eligible phases mod 30030 | Core-prime starts | Start/mask pairs with all 12 designated primes | Consecutive windows |
|---:|---:|---:|---:|---:|
| 12 | 80 | 423 | 3 | 0 |
| 24 | 80 | 378 | 8 | 0 |

This only excludes these exact charts up to the stated ceiling, not other ramps. An eligible phase supports a *subcube*: each switch independently has zero, one or two eligible positions, since its choices do not shift any other offsets. In both orientations the numbers of phases supporting 1,2,4,8,16 masks are respectively 4,14,32,24,6. In the forward orientation individual mask 5 has just 8 eligible phases; masks 10 and 14 have 48 each.

## Conditional distribution, not just a wheel heuristic

For forward mask w, let ν_p(w) be the number of represented residues of its 12 positions modulo p. Exact ratios of the prime-tuple singular series to mask 5, in mask order, are:

    7735/3888, 91/54, 455/144, 1729/648,
    85/36, 1, 105/32, 133/72,
    5950/1539, 238/81, 280/57, 7/2,
    38675/8208, 1547/864, 195/38, 39/16.

Only primes p<=222 enter a ratio: above the span all 12 positions are distinct mod p and the factors agree. Each finite factor is (p−ν_p(w))/(p−ν_p(5)). Thus the leading prime-tuple weight is largest at mask 14, 195/38 times mask 5. Under the prime-tuples conjecture for these fixed patterns and their one-point extensions, these would also be the asymptotic consecutive-window ratios, since adding any one unwanted prime costs one extra log and there are only finitely many positions. The scan itself is unconditional and has no consecutive windows from which to estimate these weights.

## Exact replay

```js
const M=30030,X=3e10,W=[2,3,5,7,11,13],lim=Math.floor(Math.sqrt(X+222)),bs=new Uint8Array(lim+1),ps=[];
for(let p=2;p<=lim;p++)if(!bs[p]){ps.push(p);for(let i=p*p;i<=lim;i+=p)bs[i]=1;}
function inv(m,p){let n=p,x=1,y=0;while(n){let q=Math.floor(m/n);[m,n]=[n,m-q*n];[x,y]=[y,x-q*y];}return (x%p+p)%p;}
const filter=ps.filter(p=>p>=17).map(p=>[p,inv(M%p,p)]);
function prime(n){if(n<2)return false;for(let p of ps){if(p*p>n)break;if(n%p===0)return n===p;}return true;}
function tape(A,B,x,y,z,w){
 const b=j=>(w>>j)&1;
 let a=[0];
 for(let g of [A+6*b(0),A+6*(1-b(0)),A+6*b(1),A+6*(1-b(1)),x,y,z,B+6*b(2),B+6*(1-b(2)),B+6*b(3),B+6*(1-b(3))])a.push(a.at(-1)+g);
 return a;
}
for(let [A,B,x,y,z,want] of [[12,24,12,18,24,[423,3,0]],[24,12,24,18,12,[378,8,0]]]){
 const S=Array.from({length:16},(_,w)=>tape(A,B,x,y,z,w)), C=S[0].filter(u=>S.every(T=>T.includes(u)));
 let c=0,raw=0,k=0,pcount=0;
 for(let r=0;r<M;r++){
  const flags=S.reduce((m,T,w)=>m|(T.every(u=>W.every(p=>(u+r)%p))<<w),0);
  if(!flags)continue;pcount++;
  let L=Math.floor((X-r)/M)+1,dead=new Uint8Array(L);
  for(let s of C)for(let [p,d] of filter){let i=((p-(r+s)%p)*d)%p;for(;i<L;i+=p)if(i*M+r+s!==p)dead[i]=1;}
  for(let i=0;i<L;i++)if(!dead[i]){
   c++;let n=i*M+r;
   for(let w=0;w<16;w++)if(flags>>w&1){
    let T=S[w];if(!T.every(t=>C.includes(t)||prime(n+t)))continue;
    raw++;let ok=true;
    for(let t=2;t<222;t+=2)if(!T.includes(t)&&prime(n+t)){ok=false;break;}
    if(ok)k++;
   }
  }
 }
 if(pcount!==80||[c,raw,k].join()!==want.join())throw Error([A,c,raw,k,pcount]);
}
```

## Archive parallels, not implications

- The [one-cell chord–disk Hamilton gap](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/chord-disk-hamilton-microscopic-lower-spectrum.md) confines a near-minimum spectrum to a finite central register. Here the fixed 222-span likewise makes an infinite product ratio finite, but does not give a witness.
- The [Moore-hexagon complete-graph cover](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/moore-ferrers-two-move-hexagons-from-distance-two-cover.md) counts closed walks before subtracting those that close in the tree; our two counters likewise separate the designated-site coincidence from the event with no extra prime.
- The [dyadic sandwich's divisor-order staircase](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/dyadic-sandwich-double-divisor-balance-and-guarded-ferrers.md) prunes possibilities by named mandatory prime factors without promoting survivors to certified examples.
- [Principia's public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#cycle-diophantinecombinatorial-bounds) has a comparable logic issue in its corner-deletion audit: an exact lift can give a finite container without making a terminal-preserving contraction. This is a methodological comparison, not a transfer of a Collatz estimate to primes.
