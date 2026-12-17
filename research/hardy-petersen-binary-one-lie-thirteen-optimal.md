# Exactly thirteen Petersen edge reads with one wrong bit

Subtract a particular solution of the trusted pentagon parity equations; the residual is a cut on ten Petersen vertices ([perimeter lattice](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md)). Earlier [theta-first decoding](https://github.com/eliottcassidy2000/math/blob/03ebdb9b74072431871b96e5e68daae83b276fda/research/hardy-petersen-pentagon-phase-robust-edge-calibration.md) cost 14. Here 13 suffice with no repeated edge.

Pad a depth-d decision tree to exactly d (allowing rereads for this lower bound). A cut has d+1 distinct possible transcripts: no lie, or one lie with its first divergence from the truthful execution at a specified position. Distinct cuts must have disjoint transcripts. Thus 512(d+1) <= 2^d, which fails at d=12.

The constructive recurrence below keeps candidates U needing no lie and W needing one lie so far. On a proposed query, move the inconsistent U candidates to W and discard the inconsistent W candidates. The verifier checks all 7,168 cut/lie-position choices. The claim is only binary; it is not a decoder for arbitrary errors in combined rational color data.

```js
const V=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
const C=Array.from({length:512},(_,s)=>E.reduce((m,[i,j],e)=>
  m|((((s>>i)^(s>>j))&1)<<e),0));
(U,W,A,r)=>{if(U.length+W.length===1)return U[0]??W[0];if(!r||U.length*(r+1)+W.length>2**r)return null;for(let e=0;e<15;e++)if(A>>e&1){let a=[];for(let z=0;z<2;z++){const p=x=>(x>>e&1)===z;const v=solve(U.filter(p),[...W.filter(p),...U.filter(x=>!p(x))],A^(1<<e),r-1);if(v===null)break;a.push(v);}if(a.length===2)return [e,...a];}return null}
const tree=solve(C,[],32767,13);
if(tree===null)throw Error("no tree");
let worst=0;
for(const c of C)for(let lie=-1;lie<13;lie++){
  let s=tree,d=0,used=0;
  while(Array.isArray(s)){
    const e=s[0];
    if(used>>e&1)throw Error("reread");
    used|=1<<e;
    s=s[1+((c>>e&1)^(d===lie?1:0))];
    d++;
  }
  if(s!==c)throw Error("decode");
  worst=Math.max(worst,d);
}
console.log(C.length*14,worst); // 7168, 13
```

Feedback before the whole theta is read saves one query. This still says nothing about deterministic prime-pair cancellation.
