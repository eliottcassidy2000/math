# Two more reverse moves put an odd square at the first spill

For every k≥10 and exact v≥0 there are infinitely many seeds x=8^k m−5 with m≡1 mod 8 and v₃(m)=v whose first spill has a fresh smaller **odd-square** source. For fixed v the reverse length remains at most 6.79336…k+O(1), with the coefficient defined by the exact bound below. The large seed is 3 mod 8, so this is not a pair with both sources square. The construction chooses seeds on a sparse family, not arbitrary prescribed seeds, and does not extend the separate 78-inverse exclusion.

## Proof

Use the [11/5 negative-shadow policy](https://github.com/eliottcassidy2000/math/blob/81f01414597f1b03cf592d96a1a95d686df90323/research/collatz-first-spill-uniform-negative-shadow-potential.md). Put m=3^v u, h=2k−1+v. The first spill is y=(9^k m−5)/2. Its fresh odd parent is 3^h u−2. The policy traces h odd inverses from the shadow −2 in L≤floor((11h+32)/5) shortcuts, ending at −N. Add η=[N≡1 mod 3] even inverses, and put W=2^(L+η), B=2^η N. The resulting affine height is Wu−B. All shadow-step lifts are integral and positive for sufficiently large u by the source construction.

Take d≥3 consecutive odd inverses so the new height R satisfies R+1=2^d(Wu−B+1)/3^d. This is the natural height-saving finish, but R≡7 mod 8 and cannot itself be a square. Require R≡1 mod 3 and append one even inverse followed by one odd inverse. The final source is
```
Q=(4R−1)/3 ≡ 1 (mod 8).
```
These two inverse moves are the shortest repair possible: an even inverse has valuation 1 on an odd R, and a legal odd inverse preserves R≡7 mod 8.

Write S=2^d, J=3^d and A=8^k3^v. The exact terminal requirement on u is
```
Wu−B+1 ≡ 2 S⁻¹ J (mod 3J),
3^v u ≡ 1 (mod 8).
```
Here S⁻¹ can be read mod 3. The first congruence implies u is a ternary unit by the choice of η. CRT leaves one class u=u₀+8·3Jt. In this class Q=Q₀+Pt with P=2^(L+η+d+5), a pure power of 2. Since Q₀≡1 mod 8, it is a square modulo P. Choose a root r mod P, then take Q=(r+Pj)², j tending to infinity. This gives exact integer u in the required class, not just arbitrarily many local square tests.

The slope of Q as a function of u is 4SW/(3J). Choose d≥3 so 4SW<3JA. Then 0<Q<x for sufficiently large u. If d₀ is the least d≥0 with 2^(floor((11h+32)/5)+1+d)<A3^d, taking d=max(3,d₀+1) is sufficient because 4/3<3/2. Total length L+η+d+3 is at most 2+floor((11h+32)/5)+d₀+5. The odd incoming edge differs from the large seed's even arrival, and the large seed has not yet dropped at this spill. This does not assert the two paths have no earlier intersection.

For fixed k,v and a fixed shadow policy/d, put ρ=4SW/(3JA). In the constructed progression the number of large seeds ≤X whose specified rival is an odd square is (4/P)√(ρX)+O(1), since there are four square roots of Q₀ mod P. This is an exact count for this one progression, not a density claim for all first-spill joins.

## Exact replay

Append to the [source replay](https://github.com/eliottcassidy2000/math/blob/81f01414597f1b03cf592d96a1a95d686df90323/research/collatz-first-spill-uniform-negative-shadow-potential.md), which supplies cert.D. This checks three explicitly constructed squares at each of 24 (k,v) pairs, simulating both shortcut orbits back to the named spill.

```js

const mod=(a,n)=>(a%n+n)%n;
function inv(a,m){let [r,s,x,y]=[a,m,1n,0n];while(s){const q=r/s;[r,s,x,y]=[s,r%s,y,x-q*y];}if(r!==1n)throw Error('inverse');return mod(x,m);}
function build(k,v,D){
 let h=2*k-1+v, N=2n,L=0;const R=3n**10n;
 for(let j=0;j<h;j++){
   let found=false;for(let a=1;a<=12;a++){const z=(2n**BigInt(a)*N+1n);if(z%3n)continue;const M=z/3n;
    if(M%3n&&5*a-11+D[Number(M%R)]<=D[Number(N%R)]){N=M;L+=a;found=true;break;}
   }if(!found)throw Error('policy');
 }
 const eta=N%3n===1n?1:0, W=2n**BigInt(L+eta), NN=N<<BigInt(eta), A=8n**BigInt(k)*3n**BigInt(v);let d=3;
 while(4n*W*2n**BigInt(d)>=A*3n**BigInt(d+1))d++;
 const S=2n**BigInt(d), J=3n**BigInt(d), H=3n*J;
 const c=mod((NN-1n+2n*inv(S,3n)*J)*inv(W,H),H);
 const u0=c+H*mod((inv(3n**BigInt(v),8n)-c)*inv(H,8n),8n);
 const Q=z=>(4n*(S*(W*z-NN+1n)/J-1n)-1n)/3n;
 const q0=Q(u0), P=Q(u0+8n*H)-q0;
 if((P&(P-1n))||mod(q0,8n)!==1n)throw Error('square progression');
 let w=1n;
 for(let b=3n;(1n<<b)<P;b++)if(mod(w*w-q0,1n<<(b+1n)))w+=1n<<(b-1n);
 if(mod(w*w-q0,P))throw Error('square root');
 const T=z=>z%2n?(3n*z+1n)/2n:z/2n;
 for(let j=1n;j<=3n;j++){
   const t=((w+j*P)**2n-q0)/P,u=u0+8n*H*t,x=A*u-5n,y=(9n**BigInt(k)*3n**BigInt(v)*u-5n)/2n,q=Q(u);
   if(!(u%3n&&q>0n&&q<x&&q===(w+j*P)**2n))throw Error('height');
   let a=x,b=q;
   for(let i=0;i<3*k+1;i++){a=T(a);if(a<x)throw Error('predrop');}
   for(let i=0;i<L+eta+d+3;i++){if(i===L+eta+d+2&&b%2n!==1n)throw Error('fresh');b=T(b);}
   if(a!==y||b!==y)throw Error('join');
 }
 return [k,v,L,d,P.toString(),mod(q0,P).toString()];
}
console.log([10,11,16,20,30,50].flatMap(k=>[0,1,2,5].map(v=>build(k,v,cert.D))));
```
