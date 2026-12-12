# Extremal Rule 30 rows cannot be consecutive

2026-12-12. Continue [Shannon’s exact static row minimum](https://github.com/eliottcassidy2000/math/commit/3bea33c1ecbbc35efe8856e8f86e74acee4735da). A good window is a five-bit rotation of 11000 in zero-indicator coordinates. For width n≥10 the least positive bad-window count b(n) is (4,2,3,3,2) by n mod five. **Every row attaining b(n) updates to a row with exactly b(n)+1 bad windows if 5 does not divide n, or exactly six if 5 divides n.** In particular no minimum row can follow another. The number of labeled least-positive-cost rows is n when 5 does not divide n, and n(n−5)/5 otherwise.

For any non-honeycomb orbit periodic in time with period h and width n≥10, write B for the total bad windows. Combining the row result with Shannon’s clean-line bound gives
```
B >= max(n, 5h)                          if 5 divides n,
B >= max(n, ceil((b(n)+1/2)h))             otherwise.
```
Indeed two successive minimum rows are impossible, and each minimum row has a distinct successor with the stated extra cost. If 5 divides n, charge each minimum and its successor as a pair of average at least five; all other rows cost at least five. Otherwise at most floor(h/2) rows can be minima. This is a periodic-cylinder bound, not a result about the single-seed evolution or a claim that the new lower bound is attained.

## A finite skeleton with expandable pure stretches

Use the de Bruijn graph on four-bit states, whose edges append one bit. The five zero-cost edges form a single directed 5-cycle; other edges cost one. Cut a nonzero row at a bad edge. A rooted skeleton is the ordered list of its b bad edges. Between two successive bad edges the unique zero path is either a mandatory zero-length gap at an off-cycle vertex, or a directed path of uniquely determined length r in 0,…,4 along the five-cycle with any number q≥0 of additional full turns. A closing gap obeys the same rule.

Let L be b plus the sum of the minimum gap lengths, and s the number of expandable gaps. The finite census of (L,s) for b≤4 is in the replay. At positive minimum cost and n≥10 the only relevant triples (b,L,s) by residue 0,1,2,3,4 are (4,10,2), (2,6,1), (3,7,1), (3,3,1), (2,4,1), with respectively 4,2,3,3,2 rooted skeletons. The one-slot cases have a unique distribution of the added turns. The two-slot case has 1+(n−10)/5 distributions. Counting labeled rows rooted at a bad position and double-counting positions multiplies the resulting trace coefficient by n/b; this does not assume the row has full rotation period. The one-slot cases do have full period: their only positive good run is distinguished under rotation, so each consists of a single rotation orbit.

## Removing turns preserves the next cost

Rule 30’s next row uses the radius-one map. Thus the badness of a next five-window is a function of seven old consecutive bits. A zero gap carrying q≥3 full turns gives a continuous pure wave segment of at least 19 old bits (the gap’s windows plus the four initial bits). Delete five consecutive bits in that segment with at least seven pure bits on either side. Their length is one wave period. Outside the deletion the nearby seven-bit windows are unchanged, except windows crossing the join which still lie entirely in the pure segment and have the prescribed phase. Every seven-window lost or newly affected is pure, hence causes a good next five-window: a pure wave updates to a pure wave. This leaves both the current bad count and the next bad count unchanged. The underlying de Bruijn skeleton is unchanged; only one expandable gap has one fewer turn.

Starting with any minimum row n≥10, remove turns until every expandable coordinate has q≤2. The width stays ≥10 (a removal leaves at least two turns in that gap), keeps its residue, and the largest reduced width among the five listed skeleton types is 30. Thus computing the one-step cost for every minimal row of widths 10 through 30 proves the all-width formula, not just a finite pattern.

## Exact replay

```js
const W=new Set(Array.from({length:5},(_,i)=>parseInt("1100011000".slice(i,i+5),2)));
const g=Array(16).fill(-1),bad=[];
for(let x=0;x<16;x++)for(let b=0;b<2;b++){let y=(2*x+b)&15;if(W.has(2*x+b))g[x]=y;else bad.push({x,y});}
function gap(u,v){
 if(g[u]<0||g[v]<0)return u===v?[0,0]:null;
 for(let r=0;r<5;r++,u=g[u])if(u===v)return [r,1];
 throw Error("not cycle");
}
function census(b){const T={};
 function go(first,last,i,L,k){
  if(i===b){const p=gap(last.y,first.x);if(!p)return;const key=[L+p[0]+b,k+p[1]];T[key]=(T[key]||0)+1;return;}
  for(const e of bad){const p=gap(last.y,e.x);if(p)go(first,e,i+1,L+p[0],k+p[1]);}
 }
 for(const e of bad)go(e,e,1,0,0);return T;
}
const T=[{},...Array.from({length:4},(_,i)=>census(i+1))];
function binom(n,k){let z=1;for(let j=1;j<=k;j++)z=z*(n-k+j)/j;return z;}
function count(n,b){return n/b*Object.entries(T[b]).reduce((s,[key,c])=>{const [l,h]=key.split(',').map(Number),j=(n-l)/5;return s+c*(!h?+(n===l):j>=0&&Number.isInteger(j)?binom(j+h-1,h-1):0);},0);}

const cost=a=>a.reduce((s,_,i)=>{let w=0;for(let j=0;j<5;j++)w=2*w+a[(i+j)%a.length];return s+!W.has(w);},0);
const step=a=>a.map((z,i)=>1^a[(i+a.length-1)%a.length]^(z&a[(i+1)%a.length]));
function gen(n,b){const out=new Set();
 function go(first,last,V,parts,L){
   if(V.length===b){const p=gap(last.y,first.x);if(!p)return;const j=(n-b-L-p[0])/5;if(j<0||!Number.isInteger(j))return;
    function digits(i,q,s){if(i===b){if(q===0){if(s.length!==n)throw Error(s);for(let j=0;j<n;j++)out.add(s.slice(j)+s.slice(0,j));}return;}
     const [g0,flex]=parts.concat([p])[i];for(let z=0;z<=(flex?q:0);z++){let t=V[i].y,piece=String(t&1);for(let l=0;l<g0+5*z;l++){t=g[t];piece+=t&1;}digits(i+1,q-z,s+piece);}
    }
    digits(0,j,'');return;
   }
   for(const e of bad){const p=gap(last.y,e.x);if(p)go(first,e,V.concat(e),parts.concat([p]),L+p[0]);}
 }
 for(const e of bad)go(e,e,[e],[],0);return [...out].map(s=>[...s].map(Number));
}

let checks=0;
for(let n=10;n<=30;n++){
 const b=[4,2,3,3,2][n%5],A=gen(n,b),want=n%5?n:n*(n-5)/5;
 if(A.length!==want||count(n,b)!==want)throw Error("census");
 for(const a of A){if(cost(a)!==b||cost(step(a))!==b+(n%5?1:2))throw Error([n,a]);checks++;}
}
console.log({checks,T});
```
