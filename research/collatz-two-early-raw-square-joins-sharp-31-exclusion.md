# The two early raw-square joins are impossible through length 31

2026-12-16. The earlier length-30 exclusion used the nonintersection of the ternary cylinders. At 31 that obstruction is no longer enough: there are exactly **three** overlapping pairs after keeping the individually square-eligible tapes. Each is now excluded by a simple odd-prime obstruction on the joint quadratic equation. Thus with the [genuine pair at 32](../research/collatz-a-genuine-pair-of-early-raw-square-joins-at-32.md), the minimum of the maximum of the two lengths is exactly 32. The setup is the positive shortcut from n=8^k m−5 with k≥7 and m positive and 1 mod 8, and the same common seed and two raw square marks as the [original scan](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md).

For landing j, with inverse word length L and h odd inversions, write its square equation D_j X_j²=F_j B+C_j, where D_j=2^j3^(h−j), F_j=2^L+3^h and C_j is the signed constant found by the inverse compiler. A contracting tape necessarily has h>j. Keeping the seed in common gives U x²−V y²=N by eliminating B and removing gcd(U,V). If an odd prime p divides N exactly once and UV is a nonzero nonsquare modulo p, reduction mod p forces x≡y≡0 mod p, contradicting N mod p². Merely looking for point-solutions modulo p would miss this obstruction.

| Lengths | Prime p | UV mod p | N/p mod p |
| --- | ---: | ---: | ---: |
| 31,28 | 43 | 2 | 9 |
| 31,21 | 41 | 14 | 24 |
| 29,31 | 773 | 444 | 771 |

The individually admissible counts are 236731 and 3638. The exact join below lists **all** matching ancestral/descendant cylinders, not just the shortest partner for each second tape. The input arithmetic and height pruning follow the earlier compiler. An all-odd suffix is a lower bound on the inverse label after any allowed remaining steps (the odd inverse is below the even inverse on positive labels, and repeatedly taking the odd affine inverse decreases the value). Affine endpoint comparisons are checked at the least possible B and extended by slope. Ignoring any extra conditions among the two arms can only enlarge the candidate set here.

The prior small-valuation dyadic shortcut needs a guard extension at this horizon. With C=(b−d_j·d)/2^j and odd denominator D=d/2^j, set t=3k−j. Square-testing the raw sum modulo 2^(t+3) amounts to testing (C+3^j F·2^t)D modulo 2^(t+3). This uses m=1 mod 8 and the fact that D is odd; multiplying by D instead of dividing multiplies the raw sum by a square unit. The observed root class can exist exactly when this residue is zero, or has even valuation e with odd part 1 modulo 2^min(3,t+3−e). Once t≥v₂(C)+3, results stabilize for all larger k. The scan accepts a tape if *some* eligible k survives; this is safe for exclusion even if separate tapes select different k. An odd divisor p of F sees only the raw constant, and checking it at every prime power of F is the inherited individual guard.

## Replay

```js

function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;const I=new Map;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');const z0={l,w,h,a,b,d,z};if(!guard(z0,z===7?1:2)){let r=P[Math.max(0,h-(z===7?1:2))],key=l*100+h;let v=I.get(key);if(v===undefined){v=r===1n?0n:inv((a/g)%r,r);I.set(key,v);}const R=mod(-b/g*v,r);good.push({...z0,R,r});}}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v<17){if(v%2||mod(c*D,8n)!==1n)return 2n;}else{
 const F=2n**BigInt(w.l)+3n**BigInt(w.h);let ok=false;
 for(let k=7;k<=Math.max(7,Math.ceil((v+j+3)/3));k++){
   let t=3*k-j, M=1n<<BigInt(t+3), u=mod((C+3n**BigInt(j)*F*(1n<<BigInt(t)))*D,M),e=0;
   if(u===0n){ok=true;continue;}
   while(u%2n===0n){u/=2n;e++;}
   if(!(e%2)&&mod(u,1n<<BigInt(Math.min(3,t+3-e)))===1n)ok=true;
 }
 if(!ok)return 2n;
 }
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}


const A=scan(7,3n,2n,31),B=scan(10,9n,4n,31), ix=new Map, hits=[];
for(const b of B){let k=b.r+":"+b.R; if(!ix.has(k)) ix.set(k,[]);ix.get(k).push(b);}
const roots=new Map;
for(const a of A){let k=a.r+":"+a.R;if(!roots.has(k))roots.set(k,[]);roots.get(k).push(a);
 for(let r=a.r;r>=1n;r/=3n)for(const b of ix.get(r+":"+(a.R%r))??[])hits.push([a,b]);}
for(const b of B)for(let r=b.r/3n;r>=1n;r/=3n)for(const a of roots.get(r+":"+(b.R%r))??[])hits.push([a,b]);
if(A.length!==236731||B.length!==3638||hits.length!==3)throw Error("census");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=w=>{let j=w.z===7?1:2,c=3n**BigInt(j);return[w.d/c,2n**BigInt(w.l)+3n**BigInt(w.h),(w.b-BigInt(w.z)*w.d)/c];};
const primes={"31,28":43n,"31,21":41n,"29,31":773n};
for(const [x,y] of hits){
 let [D,A,C]=f(x),[E,B,F]=f(y),U=B*D,V=A*E,N=B*C-A*F,g=gcd(U,V);
 if(N%g!==0n)throw Error("reduction");U/=g;V/=g;N/=g;
 const p=primes[x.l+","+y.l];if(!p||N%p||N%(p*p)===0n||pw(mod(U*V,p),(p-1n)/2n,p)!==p-1n)throw Error("local obstruction");
 for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("not prime");
}

```
