# Eight phases lower the reflected-core cap to 14, but the prime residue test needs 18

The [four-phase core](https://github.com/eliottcassidy2000/abstract-structures/blob/aead597d955f3734831b261c091e05921e01a906/abstract-concepts/gilbreath-reflected-period-four-core-sharp-height-sixteen.md) needs height 16. [Its cap-16 prime check](https://github.com/eliottcassidy2000/math/blob/5339174966a65763aee8aa5c0799f78e07032469/research/weil-gilbreath-period-four-cap-sixteen-prime-obstruction.md) excludes every translate modulo 3, regardless of even tail. On an **eight-periodic half-line**, with the same prescribed four-phase shape of the first three parity bits and even tail, the minimum cap is **14**. But the least cap admitting even one phase that survives the infinite modulo-3 test after some uniform translation is **18**.

This is a statement about periodic cores. The new cap-14 witness does not start at the exact terminal row 00100, and mod-3 admissibility does not make the cap-18 witness a row of actual prime gaps.

## Witness for height 14

In time order, the first three entries of the eight phases are
```
(0,2,5) (1,1,3) (1,2,3) (2,3,5)
(2,0,3) (1,3,3) (1,2,5) (2,3,1).
```
Append the following as spatial columns, and then zero forever:
```
6  8  6  8  8  6  8  6
0 14 14 14  0 14 14 14
14 14 0  0 14 14  0  0
14  0 14 0 14  0 14  0
14 14 14 14 14 14 14 14
```
Checking the cyclic differences between adjacent columns proves this witness without an infinite computation. The parity is the specified clock. At cap 14 there are six marked integer heads admitting an infinite continuation, or three up to shifting time by four.

## Modulo 3 requires height 18

At height 17, the longest residue-safe finite prefix across all phases and translates has 9 half-gaps: three at the head, up to six thereafter. Thus the first 10 half-gaps already exclude any row of primes greater than 3, even nonconsecutive, if the full clock requirements hold on those columns. This checks all local finite continuations, not only those that can continue indefinitely without the residue test.

At height 18 take the eight-phase head
```
(0,2,7) (1,1,3) (5,6,7) (2,7,1)
(2,0,7) (1,3,3) (3,4,7) (2,5,1).
```
Its first even columns are (8,10,10,8,8,10,10,8), (0,18,0,18,0,18,0,18), and (18,18,18,18,18,18,18,18); append zeros forever. Read phase zero, translate each half-gap by 3, and start at residue 1 modulo 3. The running residues in the first six steps are 1,2,1,2,2,2 and then stay 2. In particular this escapes the prime-*3* wheel only, not the primality requirement for actual primes. An eventual constant-gap tail cannot be an infinite row of consecutive-prime gaps.

## Cap 18 passes every finite prime wheel, and yields arbitrarily long nonconsecutive prime packets

In phase zero the doubled prefix offsets are 0,0,4,18,34,34,70 and then 70 forever. Thus the set of offsets is exactly {0,4,18,34,70}; it misses a residue class modulo each prime (check 2,3,5; for primes at least 7 there are only five offsets). For each prime, set the translation variable A to zero modulo that prime and choose a starting residue x avoiding the negatives of the offsets. This proves simultaneous local admissibility of every finite packet of forms x+2jA+C_j, with C_j the stated offsets. Their linear parts (1,2j) are pairwise nonproportional. The [finite-complexity prime-forms theorem](https://annals.math.princeton.edu/2010/171-3/p08), using the [Green–Tao–Ziegler inverse theorem](https://arxiv.org/abs/1009.3998), gives prime values in arbitrarily large positive boxes in x,A for any fixed packet length. The resulting primes increase. Their uniform half-gap translation disappears at the first absolute difference.

For example A=1560, x=42703 gives the twelve primes 42703, 45823, 48947, 52081, 55217, 58337, 61493, 64613, 67733, 70853, 73973, 77093. This proves the cap-18 core can be seen in arbitrarily long translated *nonconsecutive* prime packets. It does not furnish one infinite prime sequence or a consecutive-prime packet. In particular it places a limit on simply adding more modular tests to this reflected-core model.

## Finite certificate

Index time cyclically by t. The previous phase's gap gives the absolute difference, so adjacent columns satisfy w_t=v_t±v_(t−1), with plus forced when v_(t−1) is odd. To list the heads, enumerate triples of the stated parities. For a directed time step, the first two entries of the previous triple are the absolute differences of the current triple; reject odd drops. The third entries on the two sides determine the first even column by addition, and must sum to at most the cap. These tests enumerate exactly all the possible heads and their first even columns. On the tail divide by two; each graph edge lists a sign-compatible next even column. Mark a residue state by the current column and the incoming residue; a transition includes the new half-gap plus the uniform translation. Reject multiples of three, including the starting residue. A surviving infinite path is equivalent to a reachable directed cycle in this finite graph. The longest-prefix code counts the currently admitted even column even if it has no successor.

```js
const heads=function heads(cap,S=8){
const P=[[0,0,1],[1,1,1],[1,0,1],[0,1,1]];
const V=P.map(bits=>{const v=[];for(let x=bits[0];x<=cap;x+=2)for(let y=bits[1];y<=cap;y+=2)for(let z=bits[2];z<=cap;z+=2)v.push([x,y,z]);return v;});
const G=V.map((group,t)=>group.map(([x,y,z])=>{const dx=y-x,dy=z-y;if((dx<0&&dx%2)||(dy<0&&dy%2))return [];return V[(t+3)%4].map((r,i)=>r[0]===Math.abs(dx)&&r[1]===Math.abs(dy)&&r[2]+z<=cap?i:-1).filter(i=>i>=0);}));
let loops=[],steps=0;
function go(Vs,start,j){if(j===S){if(j&&G[1][Vs.at(-1)].includes(start))loops.push(Vs.slice());return;}
 const d=(4-(j%4))%4,last=(d+1)%4;
 for(const k of G[last][Vs.at(-1)]){go([...Vs,k],start,j+1);steps++;}
}
for(let i=0;i<V[0].length;i++)go([i],i,1);
return {V,loops,steps};};
const compute=function compute(V,loops,B,S,mods=[1,3]){
  const n=Math.floor(B/2)+1,bits=2*n-1, pp=Array.from({length:S},(_,i)=>n**i),digits=Array.from({length:n},(_,i)=>i);
  const H=loops.map(v=>Array.from({length:S},(_,i)=>V[i%4][v[(S-i)%S]]));
  const codes=H.map(h=>h.reduce((a,[x,y,z],i)=>a+(z+h[(i+S-1)%S][2])/2*pp[i],0));
  const memoS=new Map();
  function next(c){let a=memoS.get(c);if(a)return a;const u=pp.map(p=>Math.floor(c/p)%n);
    a=[0];for(let i=0;i<S;i++){const p=u[(i+S-1)%S], v=u[i],lo=v-p,hi=v+p,j=pp[i],b=[];for(const z of a){if(lo>=0)b.push(z+lo*j);if(hi<n&&p)b.push(z+hi*j);}a=b;if(!a.length)break;}
    memoS.set(c,a);return a; }
  const mod=(r,m)=>(r%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):a;
  const summary={};
  for(const M of mods){
    const opt=M===1?[0]:Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1);
    let count=0,witness,prefixes=0;const headsPassed=new Set(), headValid=new Set();
    for(let t=0;t<(M===1?1:S);t++)for(let a=0;a<M;a++){
      const memo=new Map();
      function can(c,r){const key=c*M+r,m=memo.get(key);if(m!==undefined)return m!==0;
        const y=2*(a+2*(Math.floor(c/pp[t])%n));
        const z=mod(r+y,M); if(gcd(z,M)!==1){memo.set(key,0);return false;}
        memo.set(key,2);for(const d of next(c))if(can(d,z)){memo.set(key,1);return true;}memo.set(key,0);return false;}
      for(let i=0;i<H.length;i++)for(const s of opt){
        let r=s;let good=true;for(const x of H[i][t]){r=mod(r+2*(a+x),M);if(gcd(r,M)!==1){good=false;break;}}
        if(!good)continue;headValid.add(i);prefixes++;
        if(can(codes[i],r)){count++;headsPassed.add(i);witness??={h:H[i],t,a,s,c:codes[i],rec:[]}; if(witness.c===codes[i]&&witness.s===s&&!witness.rec.length){let c=codes[i],first=r;const seen=new Map();for(let j=0;j<1000&&!seen.has(c*M+first);j++){seen.set(c*M+first,j);witness.rec.push(pp.map(p=>2*(Math.floor(c/p)%n)));first=mod(first+2*(a+2*(Math.floor(c/pp[t])%n)),M);c=next(c).find(d=>memo.get(d*M+first)===1);if(c===undefined)break;}witness.cycle=seen.get(c*M+first);}}
      }
    }
    summary[M]={count,prefixes,headValid:headValid.size,headsPassed:headsPassed.size,samples:[...headsPassed].slice(0,25),witness};
  }
  return {summary,states:memoS.size};
};
const longest=function longest(V,loops,B,S){
const n=Math.floor(B/2)+1, p=Array.from({length:S},(_,i)=>n**i);
const H=loops.map(v=>Array.from({length:S},(_,i)=>V[i%4][v[(S-i)%S]]));
const C=H.map(h=>h.reduce((a,[x,y,z],i)=>a+(z+h[(i+S-1)%S][2])/2*p[i],0));
const U=new Map();function next(c){if(U.has(c))return U.get(c);const u=p.map(q=>Math.floor(c/q)%n);let a=[0];for(let i=0;i<S;i++){const z=u[(i+S-1)%S],v=u[i],b=[];for(const x of a){if(v>=z)b.push(x+(v-z)*p[i]);if(z&&v+z<n)b.push(x+(v+z)*p[i]);}a=b;}U.set(c,a);return a;}
let found=[];for(let t=0;t<S;t++){let best=0,w=null;for(let a=0;a<3;a++){const D=new Map();function len(c,r){const y=c*3+r;if(D.has(y))return D.get(y);const z=(r+2*a+Math.floor(c/p[t])%n)%3;if(!z){D.set(y,0);return 0;}D.set(y,Infinity);let b=0;for(const d of next(c))b=Math.max(b,len(d,z));D.set(y,1+b);return 1+b;}
for(let i=0;i<H.length;i++)for(let r=1;r<3;r++){let z=r;for(const x of H[i][t]){z=(z+2*(a+x))%3;if(!z)break;}if(!z)continue;const l=len(C[i],z);if(l>best){best=l;w=[i,t,a,r];}}
}found.push([best,w]);}return found;};
for(const [B,expected,cores,prime] of [[13,656,0,0],[14,2302,6,0],[17,6462,9,0],[18,15620,13,6]]) {
 const h=heads(B,8),r=compute(h.V,h.loops,B,8,[1,3]).summary;
 if(h.loops.length!==expected||r[1].headsPassed!==cores||r[3].count!==prime)throw Error([B,h.loops.length,r]);
 if(B===17&&Math.max(...longest(h.V,h.loops,B,8).map(x=>x[0]))!==6)throw Error("prefix cutoff");
}
```

The transition before the residue check is the reflected absolute-difference equation, not an assertion that the consecutive-prime tape falls into this finite-state family. The distinction matters: a longer period repairs the integer height bound while leaving a separate modular gap.
