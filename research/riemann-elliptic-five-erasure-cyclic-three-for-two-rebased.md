# Three-for-two trades fail even after rebasing

Starting from any of the twelve cyclic 27-lane five-erasure banks, delete three columns and insert two distinct columns, allowing arbitrary rebasing of the nine CM names. Every resulting 26-lane bank with ambient distance at least six has **at most four eligible CM characters**. Nine are needed. This extends [Euclid's fixed-name trade test](https://github.com/eliottcassidy2000/abstract-structures/blob/ef677ef7547ad8623d8c939fd2b6012ed35f6578/abstract-concepts/elliptic-five-erasure-26-three-for-two-cyclic-trades.md) and [the rebased two-for-one result](https://github.com/eliottcassidy2000/math/blob/5a378215c5cb526ea95742491b731098d934776d/research/riemann-elliptic-five-erasure-all-twelve-cyclic-rebasing.md). It does not rule out a nonlocal 26-lane bank.

Unit multipliers on cyclic coordinates modulo nine give the two six-bank orbits represented by seed triples (3,11,37) and (3,11,41). Rotation lets the first deleted lane be one of the three seeds. For each retained code, a proposed CM row a needs no more than ten ones by the projected Hamming bound in the two-for-one replay. A competing character b, restricted outside a, has either at least six ones already, five and needs one addition, four and needs both, or fewer and cannot work. A new column x helps precisely when a·x=0 and b·x=1. All these conditions are bitsets of possible second columns y once x is fixed. The recurrence S_h <- S_h union (S_(h-1) intersect T) counts how many eligible rows a candidate y would gain, so no rank assumption is needed.

```js
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
const B=Array.from({length:512},(_,x)=>1n<<BigInt(x)),U=(1n<<512n)-2n;
const E=Array.from({length:512},(_,u)=>Uint8Array.from({length:512},(_,x)=>wt(u&x)&1));
const M=E.map(e=>e.reduce((b,v,x)=>v?b|B[x]:b,0n));
for(const seeds of [[3,11,37],[3,11,41]]){
  const X=[];for(let t of seeds)for(let i=0;i<9;i++){X.push(t);t=((t<<1)&511)|(t>>8);}
  const C=Array.from({length:512},(_,a)=>X.reduce((m,x,i)=>m|(E[a][x]<<i),0));
  let best=0;
  for(const i of [0,9,18])for(let j=0;j<27;j++)if(j!==i)
  for(let k=j+1;k<27;k++)if(k!==i){
    const D=C.map(c=>c&~((1<<i)|(1<<j)|(1<<k)));
    let A=U, ok=true, amb=[];
    for(let a=1;a<512;a++){
      const w=wt(D[a]);
      if(w<4){ok=false;break;}
      if(w===4)A&=M[a];else if(w===5)amb.push(a);
    }
    if(!ok||!A)continue;
    for(let l=0;l<27;l++)if(l!==i&&l!==j&&l!==k)A&=~B[X[l]];
    const rows=[];
    for(let a=1;a<512;a++){
      if(wt(D[a])>10)continue;
      let F=[],G=[],Y=A&~M[a],good=true;
      for(let b=1;b<512;b++)if(b!==a){
        const w=wt(D[b]&~D[a]);
        if(w<4){good=false;break;}
        if(w===4){G.push(b);Y&=M[b];}
        else if(w===5)F.push(b);
      }
      if(good&&(!G.length||Y))rows.push([a,F,G,Y]);
    }
    if(rows.length<=best)continue;
    for(let x=1;x<512;x++)if(A&B[x]){
      let Y=A&~B[x];for(const b of amb)if(!E[b][x])Y&=M[b];
      if(!Y)continue;
      const S=[Y];
      for(const [a,F,G,Z] of rows){
        if(G.length&&!(B[x]&Z))continue;
        let T=G.length?Y&Z:Y;
        for(const b of F)if(E[a][x]||!E[b][x])T&=~M[a]&M[b];
        for(let h=S.length-1;h>=0;h--){
          const hit=S[h]&T;if(hit)S[h+1]=(S[h+1]||0n)|hit;
        }
      }
      best=Math.max(best,S.length-1);
    }
  }
  if(best!==4)throw Error("unexpected eligible count");
}
```

For both representatives the upper ceiling is attained in the count. For the first, remove lane indices 0,4,10 in orbit order and add 92,258; for the second remove 0,4,18 and add 121,163. The certification concerns exact infinite elliptic trace banks under lane loss.
