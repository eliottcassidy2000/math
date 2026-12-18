# Two-halving square marks: 144 Pell law and the 1440 middle seam

In the ordinary positive Collatz map a two-halving square mark is an odd source x with (3x+1)/4 odd and x+(3x+1)/4 a square. Assume the source is prime to 3, as it is on every hypothetical cycle. The square root is divisible by 2 (sum of odds) and 3 (the target is 1 mod 3, so the source must be 2 mod 3). Write it as 6v. Then

    7x+1=144v²,    v≡±3 mod 7,    x≡41 mod 144.

Conversely those root pins give a positive genuine two-halving mark for nonzero v satisfying them. Exactness of two halvings follows also from x≡9 mod 16. This is the same 144 as the [archived 66/Berggren aliquot rail](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_66_five_fifteen_20261028/PROOFS.md), not just an equal numeral: whenever q=12v²−1 is prime, sigma(6q)=144v²=7x+1, and the aliquot output is (7x+13)/2. The prime assumption is needed only for this aliquot overlay, not for the Collatz test.

The 1440 refinement reads v² mod 10, via (7x+1)/144. Its mod-2 part is already included in the exact word computation below; the mod-5 part acts as a named middle phase. This makes concrete the [144-wrap support-versus-read distinction](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) and [Riemann's terminal-mixing observation](https://github.com/eliottcassidy2000/math/blob/1cd10e1aa496a9b4f8d20d9c804c2226163467fe/research/riemann-collatz-144-1440-terminal-mixing.md): a free terminal phase is not the phase one is forced to reuse at a join.

## Exact 21-move separation, with actual witnesses

For an accelerated word w of k odd steps and H halvings from one marked source to another, put B=2^H, A=3^k and write By=Ax+C. The two roots obey

    B u² − A v² = (B−A+7C)/144.

The word starts with exponent two. Both root pins v,u≡±3 mod 7 are required. The finite replay below exhausts all words through 23 ordinary moves (ordinary cost k+H). It finds exactly seven individually realizable words, none below 21; exactly two meet 21:

    (2,1,1,2,6,3),   32768u²−729v²=476
    (2,1,2,2,1,1,5), 16384u²−2187v²=373.

The first witness comes from X+Y sqrt(2)=(6+16 sqrt(2))(3+2 sqrt(2))^92 with X=27v and Y=128u. Direct exact forward iteration in the replay verifies every reported word, not just its endpoint equation. The word asserts two marked starts, not that the orbit is cyclic.

The exhaustiveness check first uses the 144 congruence and a small square bank. If both k and H are even, the norm equation factors into two integers and divisors suffice. Otherwise it is X²−mY²=N with m in {2,3,6}. Multiply any nonzero solution by a power of the stated fundamental unit and, if necessary, by −1 to put X+Y sqrt(m) in [sqrt(|N|), epsilon sqrt(|N|)). Since epsilon<10, the returned integral seed has |Y|<6 ceil(sqrt(|N|)). Enumerate that finite box and all its residue orbits under the same unit. The modulus 7lr, where l and r are the two normalization factors, decides integrality of the roots and both mod-7 pins. All computations of large witnessed Collatz paths use BigInt.

## First failure of composing independently realizable words

The 23-move word (2,1,2,2,5,5) forces the end-to-end square phase 0→0 modulo 5. Each of the two 21-move words above accepts only the phase arrows 1→0 or 4→4. Thus both words can occur separately, but this 23-move word cannot immediately be followed by either 21-move word with the same middle two-halving mark. Applying 1440 to the *shared* mark gives the veto. It is the first such composition failure detected by the factor-5 read among individually realizable words: a shorter sum can involve only 21+21 or 21+22 in either order, and those phase arrows do compose. A count of admissible phase arrows is not a count of realizable triples or a cycle exclusion.

```js
// Exhaustive proof of the 21-move minimum and the first mod-5 seam.
const mod=(a,m)=>((a%m)+m)%m;
const roots=m=>[...new Set(Array.from({length:m},(_,i)=>i*i%m).filter(x=>m%7 || x%7===2))];
const tests=[64,81,49,13,17,19,25,31,125,256].map(m=>[m,roots(m)]);
const W=[];
function words(w,B,A,C,K){
  if(w.length && mod(A*41+C-B*41,144)===0){
    const D=(B-A+7*C)/144;
    if(tests.every(([m,S])=>{const T=new Set(S.map(x=>B*x%m));return S.some(x=>T.has(mod(A*x+D,m)));})){
      const Z=[0,1,4],R=Z.flatMap(x=>Z.flatMap(y=>mod(B*y-A*x-D,5)===0?[[x,y]]:[]));
      W.push({w,B,A,C,K,D,R});
    }
  }
  for(let a=w.length?1:2;a<=(w.length?22-K:2);a++) if(K+a+1<=23)
    words([...w,a],B*2**a,A*3,3*C+B,K+a+1);
}
words([],1,1,0,0);
const pin=(X,Y,l,r)=>X%l===0&&Y%r===0&&[3,4].includes(mod(X/l,7))&&[3,4].includes(mod(Y/r,7));
function solve(o){
  const H=o.w.reduce((s,x)=>s+x,0),k=o.w.length,D=o.D;
  let l,r,m,N,swap=false;
  if(k%2 && H%2){l=2**((H+1)/2);r=3**((k-1)/2);m=6;N=2*D;}
  else if(k%2){l=2**(H/2);r=3**((k-1)/2);m=3;N=D;}
  else if(H%2){l=3**(k/2);r=2**((H-1)/2);m=2;N=-D;swap=true;}
  else {
    l=2**(H/2);r=3**(k/2);
    if(!D) throw Error("unhandled degenerate square norm");
    for(let d=1;d*d<=Math.abs(D);d++) if(Math.abs(D)%d===0){
      const x=D>0?d:-d,y=Math.abs(D)/d;
      if((x+y)%2===0&&pin((x+y)/2,(y-x)/2,l,r))return {factor:true};
    }
    return null;
  }
  if(!N)return null; // X²=mY² only at zero in the nonsquare cases.
  const [i,j]=({2:[3,2],3:[2,1],6:[5,2]})[m],M=7*l*r;
  const lim=6*Math.ceil(Math.sqrt(Math.abs(N)));
  for(let y=-lim;y<=lim;y++){
    const d=N+m*y*y;if(d<0)continue;
    const z=Math.round(Math.sqrt(d));if(z*z!==d)continue;
    for(const x of z?[z,-z]:[0]){
      let X=mod(x,M),Y=mod(y,M),a=X,b=Y,t=0;
      do{
        if(pin(X,Y,l,r))return {x,y,t,l,r,i,j,m,swap};
        [X,Y]=[mod(i*X+j*m*Y,M),mod(j*X+i*Y,M)];t++;
      }while(X!==a||Y!==b);
    }
  }
  return null;
}
const G=W.flatMap(o=>{const s=solve(o);return s?[{...o,s}]:[];}).sort((a,b)=>a.K-b.K);
if(G.map(o=>o.K).join()!=="21,21,22,23,23,23,23")throw Error("word count");
const bad=G.flatMap(a=>G.flatMap(b=>a.K+b.K<=44&&!a.R.some(([x,y])=>b.R.some(([u,v])=>y===u))?[[a,b]]:[]));
if(bad.length!==2||bad.some(([a,b])=>a.K!==23||b.K!==21))throw Error("mod5 seam");
for(const o of G){
  const {x,y,t,l,r,i,j,m,swap}=o.s;
  let X=BigInt(x),Y=BigInt(y);
  for(let h=0;h<t;h++)[X,Y]=[BigInt(i)*X+BigInt(j*m)*Y,BigInt(j)*X+BigInt(i)*Y];
  const abs=x=>x<0n?-x:x;
  const v=abs(swap?X/BigInt(l):Y/BigInt(r)),u=abs(swap?Y/BigInt(r):X/BigInt(l));
  let z=(144n*v*v-1n)/7n;
  for(const a of o.w){z=3n*z+1n;for(let j=0;j<a;j++){if(z%2n)throw Error("not exact");z/=2n;}if(z%2n===0n)throw Error("not odd");}
  if(z!==(144n*u*u-1n)/7n)throw Error("not the named target");
}
console.log(G.map(({K,w,D,R})=>({K,w,D,R})),bad.map(([a,b])=>[a.w,b.w]));

```
