# Optimal ternary hyperplane cuff banks through dimension 28

Extend [Euler's cubic singular-point test](https://app.slack.com/archives/C0CR5PHT4LR/p1797029136114899), which attained the arithmetical lower bound through dimension 10. The same bound is now certified for every d=11,...,28:

    d       11 12 13 14 15 16 17 18 19 20 21 22  23  24  25  26  27  28
    minimum 28 32 37 42 48 54 60 66 73 80 88 96 104 112 121 130 140 150

The claim is finite-exact, not an asymptotic or a generic interpolation theorem.

A homogeneous cubic modulo Frobenius cubes has dimension d(d-1)+binomial(d,3); each normal v imposes at most d-1 conditions because v·grad P(v)=0 in characteristic 3. The lower bound is ceil(d(d+4)/6). Start every witness bank with the d coordinate normals. Their gradients see every X_i² X_j coefficient independently, leaving just the squarefree triples. For the other normals the row at a coordinate q consists of v_i v_j on triples {q,i,j}, zero elsewhere. Delete the q-row of the first nonzero v_q using the Euler relation. Full rank binomial(d,3) of the remaining rows certifies the bound.

The replay below is deterministic. The normal bank is the coordinate normals followed by the first successful consecutive trial of the seeded stream, so an explicit list of dense normals need not be stored. No random-rank inference is used; the replay performs arithmetic in F_3. The loop seed and content of earlier failed trials are part of the witness prescription.

```js
function bank(d, trials=4) {
  const triples=[];
  for(let i=0;i<d;i++) for(let j=i+1;j<d;j++) for(let k=j+1;k<d;k++) triples.push([i,j,k]);
  const C=triples.length,W=Math.ceil(C/32),N=Math.ceil(d*(d-2)/6);
  let seed=21342+d;
  const rng=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)>>>8)%3;
  for(let attempt=0;attempt<trials;attempt++){
    const piv=Array(C).fill(null),normals=[]; let rank=0;
    for(let t=0;t<N;t++){
      const v=Array.from({length:d},rng);
      const h=v.findIndex(x=>x);
      if(h<0){ t--;continue; }
      if(v[h]===2)for(let j=0;j<d;j++)v[j]=2*v[j]%3;
      normals.push(v.join(""));
      for(let q=0;q<d;q++)if(q!==h){
        const x=new Int32Array(W),y=new Int32Array(W);
        for(let c=0;c<C;c++){
          const [i,j,k]=triples[c],a=q===i?v[j]*v[k]%3:q===j?v[i]*v[k]%3:q===k?v[i]*v[j]%3:0;
          if(a)(a===1?x:y)[c>>5] |= 1<<(c&31);
        }
        let w=0;
        while(w<W){
          const s=x[w]|y[w]; if(!s){w++;continue;}
          const bit=s&-s,b=(w<<5)+(31-Math.clz32(bit));
          const p=piv[b];
          if(!p){piv[b]=x[w]&bit?[x,y]:[y,x];rank++;break;}
          const same=Boolean(y[w]&bit),[u,vv]=p;
          for(let i=w;i<W;i++){
            const a=x[i],b=y[i],c=same?u[i]:vv[i],d=same?vv[i]:u[i];
            const e=~(a|b),f=~(c|d);
            x[i]=(a&f)|(e&c)|(b&d);
            y[i]=(b&f)|(e&d)|(a&c);
          }
        }
      }
    }
    if(rank===C)return {d,N:N+d,rank,attempt,normals};
  }
  throw Error("No exact witness at d="+d);
}
const attempts=[];
for(let d=11;d<=28;d++)attempts.push(bank(d).attempt);
if(attempts.join()!==[0,2,0,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0].join())throw Error(attempts);
```

The two bit planes code entries 1 and 2; the zero masks are their complement. A pivot row is stored with leading coefficient 1. The displayed update adds one or two copies as needed, lane by lane via the F_3 addition table. The code removes an Euler-dependent measurement only, not a cubic coefficient.

Archive prompts: [the read-once chord atlas](https://github.com/eliottcassidy2000/math/commit/250c49e0a1f9f542f0859142233a30a4bd7497a6) motivated keeping an actual bank witness separate from the lower bound; [absolute carry selectors](https://github.com/eliottcassidy2000/math/commit/d8b3032c6ff106f3054d78d809f761034a0f7a9a) suggested peeling the known coordinate baseline; [integral blue/black reflection splitting](https://github.com/eliottcassidy2000/math/commit/1a69d96e3a968c2b2440c8b5f6ddcaed0adaf888) suggested separating repeated and squarefree symbol carriers before rank calculation.

A separate scalar modular elimination retaining all gradient rows returned squarefree ranks 165, 220, 286 and 364 at d=11,12,13,14, matching the bit-plane replay.
