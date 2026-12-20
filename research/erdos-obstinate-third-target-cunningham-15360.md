# The fixed obstinate pair templates cannot cover a third target through a 64-fold dyadic lift

**FINITE-EXACT, for the fixed translated pair family only.** The projected-hole bound with the published primitive-factor counts gives the following uniform numbers of uncovered phases. Every prime whose order divides the enlarged period is allowed, other than the residues already fixed by each pair. The two columns place the third target on opposite sides of the ordered pair.

| Period | At N−2 | At N+4 |
|---:|---:|---:|
| 3840 | ≥293 | ≥523 |
| 7680 | ≥361 | ≥823 |
| 15360 | ≥115 | ≥1042 |

These are lower bounds, not sharp deficit optima. This does not exclude arbitrary obstinate triples, other starting pair templates, or covers at other periods.

## What changed

[The previous projected bound](erdos-obstinate-third-target-projected-doubling-capacity.md) paired every new prime's order with its actual projection into Hardy's period-240 hole set. The remaining bottleneck was the number of guards per order. Use [the Cunningham Project's Table 2+(4k)](https://homes.cerias.purdue.edu/~ssw/cun/cun.html) at index d/2 for each order d in the replay's `known` map. The factors after the list of inherited rows are the primitive part; every prime of order d occurs there. In particular the published rows 512 and 768 bound the counts at orders 1024 and 1536 by 3 and 4, respectively, rather than 24 each from the generic cutoff. The table labels the short final cofactor entries P, not C. The argument uses the published factorizations as inputs; no new large-integer factorization is required.

For unlisted d retain the conservative inventory: remove the prime factors of the explicit cyclotomic value below or at 2,000,000, and bound the number of remaining distinct primes by comparing their product to the power of 2,000,001. That bound also permits nonprimitive factors, which can only weaken the result. Aggregate each inventory on its actual marked strip, of width Δ = gcd(d,240): a guard overlaps at most a single strip, with T/lcm(d,240) lifts per old hole. The spare old guards take their exact nested-or-disjoint allowance before subtracting the summed new capacities obtained from the pre-spare holes. The part borrowed from the [earlier seam-bank work](erdos-brier240-fixed-template-erasure-pareto.md) is to preserve both the mark and its inventory: many apparent guards at a given scale are the same slot, not extra ways to cover a gap.

## JavaScript replay

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const bank=[...A.map(g=>g.slice(0,2)),[61681,40],...B];
const ok=(a,s,e)=>a.some(g=>e%g[1]===g[2+s]);
const cells=Array.from({length:480},(_,i)=>[i%240,i>=240?1:0]);
const F=cells.filter(([e,s])=>!ok(A,s,e));
const X=[];
for (const omit of B) {
  const L=B.filter(g=>g!==omit).map(([p,d])=>Array.from({length:d},(_,r)=>[p,d,r,(r+d/2)%d]).filter(g=>F.some(([e,s])=>ok([g],s,e))));
  function go(i,a,f) {
    if(i===L.length){if(!f.length)X.push(a);return}
    for(const g of L[i])go(i+1,[...a,g],f.filter(([e,s])=>!ok([g],s,e)));
  }
  go(0,A,F);
}
const check=x=>{if(!x)throw Error("assertion")};
check(X.length===24);
const mod=(a,p)=>(a%p+p)%p;

const L=2000000,P=new Uint8Array(L+1).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<=L;p++)if(P[p])for(let j=p*p;j<=L;j+=p)P[j]=0;
const values=new Map([[1,1n]]);
function value(d){if(values.has(d))return values.get(d);let x=(1n<<BigInt(d))-1n;for(let j=1;j<d;j++)if(d%j===0)x/=value(j);values.set(d,x);return x;}
function ordBound(d){let count=0,x=value(d);for(let p=d+1;p<=L;p+=d)if(P[p]&&x%BigInt(p)===0n){count++;while(x%BigInt(p)===0n)x/=BigInt(p);}for(let q=BigInt(L+1);q<=x;q*=BigInt(L+1))count++;return count;}
const Ts=[3840,7680,15360];const known={32:1,64:2,96:2,128:2,160:2,192:1,256:2,320:2,384:2,480:2,512:2,640:5,768:2,960:5,1024:3,1280:3,1536:4,1920:2};function gcd(a,b){return b?gcd(b,a%b):a}
const by=Ts.map(T=>Array.from({length:T},(_,i)=>i+1).filter(d=>T%d===0&&240%d!==0).map(d=>{let e=d;while(e%2===0)e/=2;let g=gcd(d,240); return [d,known[d]??ordBound(d),g,T/(d*240/g)];}));
for(const t of [-2,4]){let best=Ts.map(()=>1e9),witness=Ts.map(()=>null),n=0;
 for(const a of X){
  const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
  const D=bank.filter(([q])=>!a.some(g=>g[0]===q)).map(g=>g[1]).sort((a,b)=>a-b)[1];
  const M=sub.map((rows,j)=>Array.from({length:j?48:240},(_,s)=>{
    const z=new Uint8Array(240);
    for(const g of rows){
      const p=BigInt(g[0]),d=g[1],q=mod((1n<<BigInt((g[3-j]+s)%d))+BigInt(t-2*j),p);
      for(let r=0,v=1n;r<d;r++,v=v*2n%p)if(v===q){for(let e=r;e<240;e+=d)z[e]=1;break;}
    }return z;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
    n++;let raw=0;
    const C=new Uint8Array(40),E=new Uint8Array(D),q16=new Uint8Array(16),q48=new Uint8Array(48),q80=new Uint8Array(80);
    for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e])){raw++;C[e%40]++;E[e%D]++;q16[e%16]++;q48[e%48]++;q80[e%80]++;}
    let first=0,next=1;if(C[next]>C[first])[first,next]=[next,first];
    for(let r=2;r<40;r++){if(C[r]>C[first]){next=first;first=r;}else if(C[r]>C[next])next=r;}
    let extra=0;for(let j=0;j<D;j++)extra=Math.max(extra,E[j]+C[j%40===first?next:first]);
    let mx={16:Math.max(...q16),48:Math.max(...q48),80:Math.max(...q80),240:1};
    for(let k=0;k<Ts.length;k++){let cc=by[k].reduce((s,[d,c,e,w])=>s+c*w*mx[e],0);let v=(raw-extra)*(Ts[k]/240)-cc;if(v<best[k]){best[k]=v;witness[k]={x,y,D,raw,extra,mx,cc};}}
  }
 }if(n!==69120||String(best)!==(t===-2?"293,361,115":"523,823,1042"))throw Error(JSON.stringify({t,n,best})); console.log({t,n,Ts,best});
}
```
