# The original row-155 near-bank needs at least seven replacements

This sharpens [Cauchy's six-replacement lower bound](./cauchy-gilbreath-row155-near-ceiling-at-least-six-swaps.md) by exhausting the six-swap case with a quadratic form on the rank-ten residual. It refers to the original 4256-read near-bank, not [the exact bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md).

Let G be target Gram minus original Gram in sign coordinates, so G_ij=2(d_old(i,j)-2240) off-diagonal and G_ii=0. It has rank ten over Q and F3, and row 9 is zero. At six swaps let X have the twelve changed sign columns normalized to +1 at row 9, and J mark removals −1 and additions +1. Then G=X J X^T. Cauchy's argument gives rank X=11; G e_9=0 gives X J 1=0, so the kernel of X is exactly the span of J 1.

For two changed columns i,j put v=X(e_i-e_j). It is in col G since its row-9 coordinate vanishes. Define q_G(v)=v^T z for any solution Gz=v. This is independent of z by symmetry. Write u=e_i-e_j. From X(J X^T z-u)=0 we get X^T z=J u+α1, and u^T 1=0 gives **q_G(v)=J_ii+J_jj**. Thus within a candidate residue class the required pairs have values −2 within removals, +2 within additions, and 0 across. Rank ten surviving modulo 3 lets us choose z with denominators prime to 3, so every such equality holds in F3. We only need to reject the corresponding two-color clique of size (6,6), not enumerate twelve masks.

The exact checks leave 72 residue classes with enough of each color, but none has a (6,6) clique in this metric. Here is the replay; bankHex is the literal hex from the original near-bank linked in Cauchy's note.

```js
function replay(bankHex) {
  const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
  const p=x=>{x^=x>>>8;x^=x>>>4;return(0x6996>>>(x&15))&1}, mod=x=>(x%3+3)%3;
  const M=bankHex.replace(/\s/g,"").match(/.{4}/g).map(x=>parseInt(x,16)), used=new Set(M);
  const G=W.map((a,i)=>W.map((b,j)=>i===j?0:2*(M.reduce((s,m)=>s+p(m&(a^b)),0)-2240)));
  const H=G.map((a,i)=>a.concat(W.map((_,j)=>+(i===j))).map(mod)), piv=[];
  for(let c=0;c<20;c++){
    const j=piv.length, k=H.findIndex((a,k)=>k>=j&&a[c]);
    if(k<0)continue;
    [H[j],H[k]]=[H[k],H[j]];
    const d=H[j][c]; H[j]=H[j].map(a=>mod(a*d));
    for(let k=0;k<20;k++)if(k!==j){
      const z=H[k][c]; H[k]=H[k].map((a,l)=>mod(a-z*H[j][l]));
    }
    piv.push(c);
  }
  const T=v=>H.map(a=>mod(v.reduce((s,x,j)=>s+x*a[20+j],0)));
  const C=new Map();
  for(let m=0;m<32768;m++)if(W.reduce((s,x)=>s+p(m&x),0)===10){
    const v=W.map(x=>1-2*p(m&(x^W[9]))), t=T(v), key=t.slice(10).join("");
    if(!C.has(key)) C.set(key,[[],[]]);
    C.get(key)[used.has(m)?0:1].push(t.slice(0,10).concat(piv.map(i=>v[i])));
  }
  let classes=0,nodes=0,found=0;
  for(const [R,A] of C.values())if(R.length>=6&&A.length>=6){
    classes++;
    const L=R.concat(A), edge=L.map(()=>new Set());
    for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
      let q=0;
      for(let k=0;k<10;k++)q+=(L[i][k]-L[j][k])*(L[i][10+k]-L[j][10+k]);
      const s=(i<R.length?-1:1)+(j<R.length?-1:1);
      if(mod(q)===mod(s)){edge[i].add(j);edge[j].add(i);}
    }
    function go(R,A,nr,na){
      if(!nr&&!na){found++;return;}
      if(R.length<nr||A.length<na)return;
      nodes++;
      const rem=nr&&(na===0||R.length/nr<=A.length/na), V=rem?R:A;
      for(let j=0;j<V.length;j++){
        const E=edge[V[j]], f=i=>E.has(i);
        if(rem)go(R.slice(j+1).filter(f),A.filter(f),nr-1,na);
        else go(R.filter(f),A.slice(j+1).filter(f),nr,na-1);
      }
    }
    go(R.map((_,i)=>i),A.map((_,i)=>i+R.length),6,6);
  }
  return {rank:piv.length,classes,nodes,found};
}
// rank 10; 72 classes; found 0.
```

The geometry is the missing relation between local receipt compatibility and actual gluing: in a rank-tight signed Gram repair the inverse residual form measures a named pair of moves exactly. The outcome is local to this particular starting bank.
