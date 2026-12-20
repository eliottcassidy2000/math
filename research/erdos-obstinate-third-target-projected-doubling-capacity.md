# Projecting back to the old clock strengthens the third-obstinate-target obstruction

[Hardy's fixed pair templates](https://github.com/eliottcassidy2000/math/blob/07b5a15e7e549af0e7a7f28461812225bbbb2fad/research/hardy-brier240-third-obstinate-target-defect.md) leave at least 46 old exponent holes at N−2 or 59 at N+4, even with the two unused period-240 primes. [Euclid's doubling bound](https://github.com/eliottcassidy2000/math/blob/426ab3ccbbdb4eba0f55dcdd667de678002b9874/research/euclid-obstinate-third-target-period480-capacity.md) counts all phases that a new prime could hit. Instead count only phases projecting to actual holes. This settles N−2 at period 1920, and settles N+4 at period 3840, still allowing every new prime of eligible order.

| Enlarged period | Guaranteed holes at N−2 | Guaranteed holes at N+4 |
|--:|--:|--:|
| 480 | 64 | 91 |
| 960 | 76 | 132 |
| 1920 | 56 | 171 |
| 3840 | inconclusive | 155 |
| 7680 | inconclusive | inconclusive |

These are lower bounds, not asserted exact optima. The scope is the same independently translated pair templates and ordering, with the already-used prime residues kept fixed. This is not a general obstruction to obstinate triples.

## Old holes and their marked projections

Fix an origin pair and let H be its period-240 hole set *before* the two unused old primes are assigned. Let J be the exact maximum cover by those two primes (the order-40 and order-80/240 nested-or-disjoint rule from Hardy). For T a dyadic refinement, after these two primes at least (|H|−J)T/240 lifted cells need covering.

For a new guard with exact order d dividing T but not 240, write g=gcd(d,240). A single chosen residue mod d intersects a phase h of H only if they agree mod g, and then in exactly T/lcm(d,240) lifted cells. Therefore its contribution is at most
```
max_r |{h in H : h ≡ r mod g}| * T/lcm(d,240).
```
Only g=16,48,80,240 occur. This upper bound uses pre-spare H, so it remains valid for **any** actual choices of the old spares; there is no assumption that choices which maximize separate contributions are compatible. Use Euclid's same small-prime scan and remaining product bound to bound how many guards of each d are available. Subtract the summed projected capacities from the lifted deficit, and minimize over 69,120 origin/template pairs for each target. Negative entries from the replay just mean this relaxation is insufficient. This is a shared cut coordinate, rather than a total-count argument.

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
const Ts=[480,960,1920,3840,7680];
const by=Ts.map(T=>Array.from({length:T},(_,i)=>i+1).filter(d=>T%d===0&&240%d!==0).map(d=>{let e=d;while(e%2===0)e/=2;return [d,ordBound(d),16*e,T/(d*15/e)];}));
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
 }if(n!==69120||String(best)!==(t===-2?'64,76,56,-81,-547':'91,132,171,155,-67'))throw Error(JSON.stringify({t,n,best})); console.log({t,Ts,best,witness});
}


```
