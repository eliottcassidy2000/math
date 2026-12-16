# Universal all-prime repair with asymptotically one defect per five gaps

The [four-gap construction](https://github.com/eliottcassidy2000/math/blob/4705bc47b4b98f428cff0f3b64aa6ebf5c7ad8ad/research/gilbreath-wheel-universal-sparse-defect-repair.md) gives a defect density at most 1/4 for every eligible mod-three word. A finite phase calculation at prime 5 improves this to **1/5**. For n≥2 vertices, write n−1=15q+r, 0≤r<15. Every such word and either common absolute half-gap residue c∈{1,2} has an all-prime admissible tape with at most
```
min(ceil((n−1)/4), 3q+ceil(r/4))−1
```
larger differences. The published worst-case lower bound floor((n−2)/10) is unchanged.

## One shared partition for all places

A macro of 15 consecutive half-gaps has 14 prescribed signs (the signs are forced by the mod-three word once c is chosen). For **every** one of the 2^14 sign strings and every nonzero entering phase mod 5, some split of the 15 gaps into three nonempty runs of length at most six admits a path whose vertices remain nonzero mod 5. This is a finite lemma; the replay below checks all 65,536 pairs. Scaling gaps and vertices by c modulo 5 shows that the same assertion holds for amplitude c=2. The outgoing phase is nonzero, so this choice can be repeated greedily for all macros.

Choose seam positions this way at 5, but then freeze them. At each larger prime p≥7, an entering nonzero vertex and a run of length ≤6 exclude at most six initial gaps: the ith new vertex is affine with coefficient 2i, a unit at p. Thus every fixed run layout chosen at 5 extends at each larger prime. For the tail of fewer than 15 gaps, use runs of length at most four. At 3 use the prescribed word, and at 2 use odd vertices. Now lift the initial gap of each run by CRT, exactly as in the four-gap construction. Across run boundaries adjust a multiple of the wheel so that the difference has the required sign and magnitude >c. Translating all gaps upward by one wheel multiple if needed maintains every difference and makes the tape positive. Each run boundary costs one larger difference; no new boundaries are required by larger primes.

The phase used to decide the split is marked at one prime, but the chosen seam positions are shared. This is different from gluing layouts that chose their boundaries independently, and different from projecting a single endpoint to a prime-residue class after the construction.

## Exact finite lemma replay
```javascript
const L=15;
function check(L,b) {
 const partitions=[];
 function split(left,a){
   if(a.length===b){if(left===0)partitions.push(a);return;}
   for(let n=1;n<=6&&n<=left;n++)split(left-n,[...a,n]);
 }
 split(L,[]);let failed=0;
 for(let bits=0;bits<2**(L-1);bits++){
  const F=[];
  for(let i=0;i<L;i++){
   F[i]=[];
   for(let len=1;len<=6&&i+len<=L;len++){
    const row=[0,0,0,0,0];
    for(let x=1;x<5;x++)for(let g=0;g<5;g++){
     let v=x,h=g;
     for(let j=0;j<len;j++){
      v=(v+2*h+20)%5;
      if(v===0)break;
      if(j+1===len)row[x]|=1<<v;
      else h+=(bits>>(i+j)&1)?1:-1;
     }
    }
    F[i][len]=row;
   }
  }
  for(let x=1;x<5;x++){
   let yes=false;
   for(const a of partitions){
    let i=0, Q=1<<x;
    for(const l of a){
     let U=0;for(let y=1;y<5;y++)if(Q>>y&1)U|=F[i][l][y];
     Q=U;i+=l;if(!Q)break;
    }
    if(Q){yes=true;break;}
   }
   if(!yes)failed++;
  }
 }
 return failed;
}
if(check(L,3)!==0 || check(16,3)!==1008)throw Error("block cover");
```
The 16-gap failure count is for arbitrary prescribed signs and a fixed entering phase. It is **not** a lower bound on the best possible global defect density, since the choice of incoming state and longer runs can change the problem.

This is a universal statement about all-prime admissible integer tapes with unrestricted gap height, not a consecutive-prime existence result. The [one-defect cap computation](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) optimizes another resource. The [blocking-set geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/90a3e2975911e6ad2cd2d038240f41580b8c022a/concepts/guarded-computation/prime-wheel-affine-blocking-set.md) and the [Sudoku 64-state seam](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md) each illustrate why the entering phase must stay named.

## The eligible-word condition improves the ratio to 4/21

The sign-string check above deliberately handles more inputs than an eligible mod-three word supplies. Restrict to eligible words and a macro of **21 gaps**. All **28,657** words of 22 letters starting at 1, at every nonzero entering phase mod 5, admit a split into four runs of lengths ≤6. Words starting at 2 follow by letter exchange, which negates the signs and the entering phase in the mod-5 test. The same shared-seam proof therefore yields the stronger asymptotic upper density **4/21**. For a finite n, writing n−1=21q+r, the exact constructive bound from this certificate is 4q+ceil(r/4)−1; take the better of this, the 15-gap formula, and the four-gap bound. This is still only an upper bound, and does not determine the sharp universal rate.

Replay of the restricted finite lemma, with a four-step endpoint dynamic program:
```javascript
const L=21, C=[];
let words=0, fail=0;
function visit(w) {
 const i=w.length;
 if(i<L+1) {
  for(let a=1;a<=(i?2:1);a++) {
   if(i>=2 && a===+w[i-1] && a===+w[i-2])continue;
   if(i>=2)C[i-2]=((+w[i-1]+ +w[i-2]+a)%3===2?1:-1);
   visit(w+a);
  }
  return;
 }
 words++;
 const A=[];
 for(let t=0;t<L;t++){
  A[t]=[];
  for(let len=1;len<=Math.min(6,L-t);len++){
   const R=[0,0,0,0,0];
   for(let x=1;x<=4;x++)for(let y=0;y<5;y++){
    let u=x,g=y;
    for(let z=0;z<len;z++){
     u=(u+2*g+20)%5;if(!u)break;
     if(z===len-1)R[x]|=1<<u;else g+=C[t+z];
    }
   }
   A[t][len]=R;
  }
 }
 for(let x=1;x<=4;x++){
  let D=[1<<x];
  for(let j=0;j<4;j++){
   const E=[];
   for(let t=0;t<L;t++)if(D[t])for(let l=1;l<=Math.min(6,L-t);l++)
    for(let y=1;y<=4;y++)if(D[t]>>y&1)
     E[t+l]=(E[t+l]??0)|A[t][l][y];
   D=E;
  }
  if(!D[L])fail++;
 }
}
visit("");
if(words!==28657 || fail!==0)throw Error([words,fail]);
```
