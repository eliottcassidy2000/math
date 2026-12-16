# A projective wheel sieve for two full ending blocks

For the [two-local-hit model with a full last block](https://github.com/eliottcassidy2000/math/blob/a8a359d3cfc66b7f2e75660fb701ad157b3a0b64/research/gilbreath-two-local-hits-full-ending-primorial-quotient.md), write the full gaps as mP and nP, with P the product of primes up to b+1. Both local hits are required; the initial block is alternating as before. The [first-near-prime lower bound](https://github.com/eliottcassidy2000/math/blob/466eb2ce93f12d3675a12254c634a70767aee299/research/gilbreath-full-ending-near-prime-multiplier-barrier.md) supplies one gate on n.

**Finite exclusion:** At each of b=1024, 2048, 4096 and 8192, **no admissible tape has n≤50,000**. Thus the cap is at least 50,001P at these widths. At width 4096, the first prime alone forces n≥1640; the joint test is about thirty times stronger. No attainment or consecutive-prime conclusion follows.

| width | first wheel | pairs after first wheel | pairs after nearby wheels | full parameter triples tested | survivors |
|---:|---:|---:|---:|---:|---:|
| 1024 | 1031 | 15,116,362 | 10,672 | 30,534 | 0 |
| 2048 | 2053 | 3,934,410 | 3,376 | 19,858 | 0 |
| 4096 | 4099 | 744,864 | 920 | 6,826 | 0 |
| 8192 | 8209 | 12,240,646 | 7,479 | 51,484 | 0 |

## Projective filter before enumerating the third letter

For p>b+1 set h=p−b−1. If n and m are both units, a hole in the two full blocks requires m/n in the direction set
```
{-y/x mod p : 1≤x,y≤h}.
```
When n=0 mod p keep all m; when m=0 keep its direction 0. The zero exceptions are kept for the complete test, not discarded by division. Enumerate m from these progressions for the first wheel rather than checking every m<n/2; then intersect analogous directions for later close primes. The scan uses the first prime and every p with 4h²≤9p, only a speed rule. All larger wheels are still checked later.

## The sharper small-prime scale and exact letter coordinates

For an odd p≤b+1 other than 3, both full blocks are stationary. A unit K is possible there exactly when the first alternating block with (C,K)=(-5,1) misses a residue: C≡−5K from the full middle gap, so dividing by K gives that scale-free tape. If it fills, p must divide K, which collapses the entire board. Include 2 in the common divisor Q of K by the stipulated even gaps, and set B=P/(3Q). In particular every prime p≤b/2+1 except 3 is forced into Q, since the even-position return −9 is a unit and runs at least p positions.

Write the last full letter as 5+3v, v≥1. The middle and last gap identity fixes
```
t=K/Q=(n−m)B/v,          C=mP−5Qt.
```
The exact scalar requirements are 2m<n, 5(n−m)<3mv<8(n−m), v | (n−m)B, and v_3(v)=v_3(n−m). The strict double inequality enforces positivity and the first hit; 2m<n enforces the second. The valuation equality keeps K a unit mod 3, so every eligible tape misses a common ternary residue. There is no arbitrary choice of C, K or the third letter left once m,n,v are chosen.

## Exact complement test for the remaining wheels

At p>b+1 the scale Q is a unit, so use local residues F=3mB, H=3nB, K=t, C=F−5t. Put k=b/2, A=2C+K, J=C+K, U=kA, V=U+bF. The offsets are the union of
```
A[0,k],    J+A[0,k−1],    U+F[0,b],    V+H[0,b].
```
Instead of drawing the whole board, enumerate the h omissions of one nonstationary full block, and reject each omission hit by either alternating lane or the other full block. A nonstationary progression is tested by one modular division and an interval check; a stationary one contributes a single address. If both full blocks are stationary, they contribute the same endpoint already visited by the alternating block, so the wheel cannot fill. This handles every relative phase with one origin. Primes >3b+1 cannot fill by cardinality.

## Integer replay
The first two checks independently recover the known narrow optima. The four wide checks certify only exclusion up to the displayed bound.

```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a;}
function opt(b,max){
 let P=[],flag=new Uint8Array(3*b+2);
 for(let i=2;i<=3*b+1;i++)if(!flag[i]){P.push(i);for(let j=i*i;j<flag.length;j+=i)flag[j]=1;}
 const small=P.filter(p=>p<=b+1), big=P.filter(p=>p>b+1);
 const p0=big[0], gates=big.filter(p=>p===p0||4*(p-b-1)**2<=9*p).map(p=>{
  const d=p-b-1, inv=new Uint32Array(p);inv[1]=1;
  for(let i=2;i<p;i++)inv[i]=p-Math.floor(p/i)*inv[p%i]%p;
  const S=new Uint8Array(p);S[0]=1;for(let x=1;x<=d;x++)for(let y=1;y<=d;y++)S[p-y*inv[x]%p]=1;
  return {p,inv,S,ls:Array.from(S.keys()).filter(i=>S[i])};
 });
 const qP=small.filter(p=>p!==3&&p>b/2+1), Qs=small.filter(p=>p!==3&&p<=b/2+1);
 function badSmall(p){
  const S=new Uint8Array(p);let nb=0,x=0;for(let i=0;i<=b;i++){
   if(!S[x]){S[x]=1;nb++;}
   x=(x+(i%2?p-5%p:p-4%p))%p;
  }return nb===p;
 }
 const required=qP.filter(badSmall), qs=[...Qs,...required], extra=small.filter(p=>p!==3&&!qs.includes(p));
 const B=extra.reduce((n,p)=>n*BigInt(p),1n);
 // P=3QB; p in large wheels: Q is a unit and cancels from all residues.
 const boards=big.map(p=>({p,B:Number(B%BigInt(p))}));
 function invmod(a,p){let x=0,y=1,q=p,d=a;while(d){const c=Math.floor(q/d);[q,d]=[d,q-c*d];[x,y]=[y,x-c*y];}return (x+p)%p;}
 function safe(b,n,m,t){
  const k=b/2;
  for(const {p,B} of boards){
   const F=3*(m%p)%p*B%p,H=3*(n%p)%p*B%p,K=Number(t%BigInt(p)),C=(F-5*K%p+p)%p;
   if(!F&&!H)continue;
   const A=(2*C+K)%p,U=k*A%p,V=(U+b*F)%p,J=(C+K)%p;
   const iA=A?invmod(A,p):0,iH=H?invmod(H,p):0;
   let x=F?(V+F)%p:(V+(b+1)*H)%p,step=F||H,found=false;
   for(let i=b+1;i<p;i++){
    if(F&&(H?(x-V+p)*iH%p<=b:x===V)){x=(x+step)%p;continue;}
    if(!F&&x===U){x=(x+step)%p;continue;}
    if(A? x*iA%p>k&&(x-J+p)*iA%p>=k : x!==0&&x!==J){found=true;break;}
    x=(x+step)%p;
   }
   if(!found)return false;
  }
  return true;
 }
 let counts=[0,0,0];
 let vDiv=new Uint32Array(3*max+1),pow3=new Uint8Array(3*max+1);
 for(let v=1;v<vDiv.length;v++){vDiv[v]=v/gcd(v,Number(B%BigInt(v)));let x=v;while(x%3===0){pow3[v]++;x/=3;}}
 const g0=gates[0];
 for(let n=3;n<=max;n++){
  const wins=[],mmax=Math.floor((n-1)/2),N=n%p0;
  const candidates=N?g0.ls.map(r=>r*N%p0):[0];
  for(const m0 of candidates)for(let m=m0|| (N?p0:1);m<=mmax;m+=N?p0:1){
   counts[0]++;
   if(gates.slice(1).some(({p,inv,S})=>n%p!==0&&!S[m%p*inv[n%p]%p]))continue;
   counts[1]++;
   let d=n-m;
   for(let v=Math.floor(5*d/(3*m))+1;3*m*v<8*d;v++){
    if(d%vDiv[v]||pow3[d]!==pow3[v])continue;
    const t=B*BigInt(d)/BigInt(v);counts[2]++;
    if(safe(b,n,m,t))wins.push([m,5+3*v,String(t)]);
   }
  }
  if(wins.length)return {b,n,wins,counts,extra,p0,gates:gates.map(a=>[a.p,a.ls.length])};
 }
 return {b,max,counts,extra,p0,gates:gates.map(a=>[a.p,a.ls.length])};
}
const rows=[[64,1500,474,485],[512,1500,514,452],
 [1024,50000,null,30534],[2048,50000,null,19858],
 [4096,50000,null,6826],[8192,50000,null,51484]];
for(const [b,cap,n,w] of rows){
 const r=opt(b,cap);
 if((r.n??null)!==n||r.counts[2]!==w)throw Error(JSON.stringify(r));
}
```
