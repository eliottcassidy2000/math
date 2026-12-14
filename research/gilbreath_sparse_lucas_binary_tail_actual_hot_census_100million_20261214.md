# Exact sparse Rule 90 replay: 5,874,552 hot trials through 100 million

You can replay the complete previous prime history without writing the quadratic difference triangle or even the quadratic sequence of right edges. Keep the exact nonlinear prefix through the *last* entry greater than one; read an old binary tail entry from the Lucas submasks only when the next nonlinear update actually reaches it. This gives a finite census extending [the earlier 200,000-launch-scale census](https://github.com/eliottcassidy2000/math/blob/b061504e143788ba850464833df439b4a80527a9/research/hardy_gilbreath_actual_hot_factor_blind_census_20261214.md), [the full-window obstruction](https://github.com/eliottcassidy2000/math/blob/9eabccac793a9d42a731d6c60d2b7e90f1400d21/research/nemenyi_gilbreath_factor_bank_prime_rank_obstruction_20261214.md) and [the selected-square test](https://github.com/eliottcassidy2000/math/blob/e5852a30fbf3f6b3c8de5fcd83341c34deebaf30/research/gilbreath_actual_unpaid_prime_squares_maximal_factor_reach_20261214.md).

## Why the omitted binary tail is exact, not a truncation assumption

Number primes so p_0=2,p_1=3; let G_i=(p_i−p_(i−1))/2 for i≥2. For the right edge E_i at launch p_i, define E_i[0]=G_i and E_i[j]=|E_i[j−1]−E_(i−1)[j−1]|. The cell E_i[j] is the ordinary jth difference of the last j+1 half-gaps read from the right. Modulo two it has parity
```
 E_i[j] mod 2 = XOR_{s subset of j} (G_(i−s) mod 2).
```
A submask s runs over the set bits of j. This follows by the binary binomial theorem for repeated differences. Inductively store exactly the prefix of E_(i−1) through its last >1 cell. If the new computation needs an old entry outside that stored prefix, it already lies in {0,1}, so parity is its *integer* value, with no choice of sign or lift. Once the new running value is itself 0 or 1 and the old prefix is exhausted, every later new value remains 0 or 1. The rest of the update can be skipped permanently; its future reads are determined by the same parity rule. Thus at each launch we know the precise last >1 cell and every entry before it. No uniform cutoff is assumed, and a long binary suffix can still carry relevant arithmetic information. The code compares every retained prefix and cutoff to an untruncated integer triangle through 20,000.

## Finite readout

Use the same one-short diagnostic as the earlier tests: let d be the stored exact prefix, F(a) the scalar fold of trial half-gap a along d, and R the radius obtained from r↦max(d_j,r−d_j), starting at 0. Count an earlier trial 1≤a<g as hot when F(a)≥R, with R>0 and the actual successor half-gap g already paid by F(g)<R. Every earlier trial is composite because g is the genuine next prime. The least prime factor q of n=p_i+2a gives the closest possible distinct sharing odd integers: n−2q and n+2q. For each trial record the largest K with **every** odd label in [p_(i−K),p_(i+K+1)] still inside those endpoints, strictly. This convention reads the complete outgoing gap of the final bank launch; it can give one fewer rank than a convention that stops at p_(i+K). In particular it gives 260 and 872 at the earlier 261- and 873-rank examples.

Through 100,000,000 there are 5,874,552 hot launch/address pairs and 141 selected prime squares. At least 830,443 pairs have K≥10, 336,306 have K≥100, 65,640 have K≥500, and 906 have K≥1,000. The largest K is 1,109 at 99,605,461→99,605,503: trial a=8 has n=99,605,477=9859·10103 and fold height 4, while the actual successor reaches height 3. The largest square clearance is 1,094 at 98,823,463→98,823,521: the hot square is 98,823,481=9941² at a=9, with height 2 while the successor reaches 0. The replay evaluates an exact integer prefix through at most 174 cells on this finite range. It performs about 123 million nonlinear recurrence updates and 52 million Lucas-bit reads in place of a dense triangle of over 16 trillion entries. The results concern the **one-short** diagnostic, not failure under the full reserve or an all-scale wall-height claim.

Archive transfers: [the Pascal inversion chart](https://github.com/eliottcassidy2000/math/blob/bbd20818291f35bcfabd321ba7aa3a11602aeb5f/research/gilbreath_pascal_transport_profiles_first_occurrence_decoder_20261214.md) supplies the Lucas addressing; [the Collatz exact carrier budget](https://github.com/eliottcassidy2000/math/commit/22f96ed9468f62d23a6b63cb086a7891836ea55d) motivates separating the mutable integer prefix from the simpler register after the crossing; and [the Kummer lifetime test](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) motivates not interpreting an omitted coordinate as dead when its restriction remains recoverable. The prefix widths observed here do not give a theoretical universal bound.

```js
function scan(N,dense=false){
 const limit=N+25000, comp=new Uint8Array((limit>>>4)+1),ps=[2];
 function marked(p){return comp[p>>>4]>>(p>>>1&7)&1;}
 for(let p=3;p*p<limit;p+=2)if(!marked(p))for(let j=p*p;j<limit;j+=2*p)comp[j>>>4]|=1<<(j>>>1&7);
 for(let p=3;p<limit;p+=2)if(!marked(p))ps.push(p);
 const nd=ps.findIndex(p=>p>N),G=new Uint16Array(ps.length);
 for(let i=2;i<ps.length;i++)G[i]=(ps[i]-ps[i-1])/2;
 function fac(n){for(let j=1;j<ps.length&&ps[j]*ps[j]<=n;j++)if(n%ps[j]===0)return ps[j];throw Error("not composite "+n);}
 let d=new Uint16Array(4096),t=d.slice(),cut=0,maxCut=0,steps=0,lucas=0,launches=0,hot=0,best=null,check=[];
 let rank=[0,0,0,0,0,0,0,0,0,0,0],Kset=[1,4,10,20,40,100,200,300,500,750,1000],fixture=[],records=[],squares=0,bestSquare=null;
 function upper(x){let a=0,b=ps.length;while(a<b){const m=(a+b)>>1;if(ps[m]<=x)a=m+1;else b=m;}return a;}
 for(let i=2;i<nd;i++){
  const p=ps[i],g=G[i+1],k=i-1;t[0]=G[i];let u=t[0]>1?1:0;
  for(let j=1;j<k&&(j<=cut||t[j-1]>1);j++){
   if(j>=t.length){const a=new Uint16Array(2*t.length);a.set(t);t=a;}
   let v=0;if(j<=cut)v=d[j-1];else{const a=j-1;for(let s=a;;s=(s-1)&a){v^=G[i-1-s]&1;lucas++;if(!s)break;}}
   t[j]=Math.abs(t[j-1]-v);if(t[j]>1)u=j+1;steps++;
  }
  const old=d;d=t;t=old;cut=u;maxCut=Math.max(maxCut,u);
  if(dense){
   const v=[G[i]];let ix=v[0]>1?1:0;
   for(let j=0;j<check.length;j++){v.push(Math.abs(v[j]-check[j]));if(v[j+1]>1)ix=j+2;}
   check=v;if(ix!==u||v.slice(0,u).some((a,j)=>a!==d[j]))throw Error("dense comparison");
  }
  let R=0;for(let j=0;j<u;j++)R=Math.max(d[j],R-d[j]);
  if(!R||g<=1)continue;
  function F(a){for(let j=0;j<u;j++)a=Math.abs(a-d[j]);return a;}
  const paid=F(g);if(paid>=R)continue;launches++;
  for(let a=1;a<g;a++){
   const h=F(a);if(h<R)continue;hot++;
   const n=p+2*a,q=fac(n),l=upper(n-2*q),r=upper(n+2*q-1)-1,K=Math.min(i-l,r-i-1);
   for(let j=0;j<Kset.length;j++)if(K>=Kset[j])rank[j]++;
   if(n===q*q)squares++;
   if(K>(best?.K??-1)||p===88301||p===3892151||p===61669607||(n===q*q&&K>(bestSquare?.K??-1))){
    const z={p,next:ps[i+1],a,n,q,cofactor:n/q,K,R,depth:u,paid,unpaid:h,lo:ps[i-K],hi:ps[i+K+1]};
    if(p===88301||p===3892151||p===61669607)fixture.push(z);
    if(K>(best?.K??-1)){best=z;records.push(z);}
    if(n===q*q&&K>(bestSquare?.K??-1))bestSquare=z;
   }
  }
 }
 return {N,nd,maxCut,steps,lucas,launches,hot,rank,Kset,best,fixture,squares,bestSquare,records:records.slice(-8)};
}
console.log(scan(20000,true));console.log(scan(100000000));
```
