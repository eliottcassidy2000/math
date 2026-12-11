# One-arc Hamiltonian jumps in the Ferrers–apex family

December 11, 2026. Change one physical arc instead of cloning a vertex in [Hadamard's one-apex Ferrers construction](hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md). Cloning an internal mark gives [a product of two outward digit reads](https://github.com/eliottcassidy2000/math/commit/495f1729726a0e7412876dce2d4535bbfbdaf614). In contrast, reversing one adjacent cross-rail arc adds two such reads, with a precise interaction when two arcs are reversed.

Use a transitive rail order, with letters \(L,R\) recording the contact with an apex \(s\): \(s\to L,\ R\to s\). Write \(H(W)\) for its Hamiltonian path count, including \(H(\varnothing)=1\). For a word \(U\,RL\,V\), swapping the two marked rail vertices to \(U\,LR\,V\) changes just their mutual arc. Write \(A\) for the binary integer of \(U\) read left-to-right with \(L=1\), and \(B\) for the binary integer of \(V\) read right-to-left with \(R=1\). The exact jump is
\[
 H(U\,LR\,V)-H(U\,RL\,V)
 =2\big(1+\lfloor A/2\rfloor+\lfloor B/2\rfloor\big).
\]
Every even positive jump \(2q\) therefore occurs by a single arc flip between two **strong** tournaments in this family. The minimum order here for a strong realization is exactly \(5+\lceil\log_2 q\rceil\) (including the apex). Moreover for \(q\ge5\) at least \(\lfloor(q-1)/4\rfloor\) distinct strong starting heights realize the same jump, all at order \(O(\log q)\).

## The absolute heights are explicit too

Use Hadamard's expansion: endpoint contributions, one for every adjacent \(RL\), and \(2^{j-i-1}\) for each \(L\) at \(i\) before an \(R\) at \(j\). For the starting word, inversions from \(U\) to \(V\) contribute \(4AB\), and those incident to the marked pair contribute \(A+B\). When merging the endpoint terms of \(U,V\), lose one for an empty \(U\) or an \(R\) at its end, and one for an empty \(V\) or an \(L\) at its start. The middle adjacent \(RL\) contributes one. Thus
\[
 H(U\,RL\,V)=H(U)+H(V)+4AB+A+B+(A\bmod2)+(B\bmod2)-1.
\]
Here \(H(U)\) depends only on \(A\), since leading \(R\)'s have no effect; by reversing and complementing the letters, \(H(V)\) depends only on \(B\). This is an exact additive-decomposition description of the possible starting heights at fixed jump: write \(q-1=u+v\), choose \(A=2u+\epsilon,\ B=2v+\eta\) with bits \(\epsilon,\eta\), and evaluate the formula. The positive integers \(A,B\) are exactly the strong cases.

For the jump itself, moving the marked \(R\) one step right adds \(A\) from earlier \(L\)'s; moving the marked \(L\) one step left adds \(B\) from later \(R\)'s. The internal adjacent-\(RL\) loss cancels the new one-unit inversion. At the outside boundaries, add one if \(U\) is empty or ends in \(R\), and one if \(V\) is empty or starts in \(L\). This gives the formula after accounting for the two low bits.

## Order and height bounds

A word yields a strong tournament exactly when it starts \(L\) and ends \(R\): otherwise the first \(R\) is a source or the last \(L\) a sink; in the passing case the first \(L\) and last \(R\) connect every rail vertex in both directions through the apex. Thus a strong flip has nonempty \(U,V\). If their combined length is \(k\), then \(\lfloor A/2\rfloor+\lfloor B/2\rfloor\le 2^{k-2}-1\), maximizing the convex power sum over the two positive lengths. This forces \(k\ge2+\lceil\log_2 q\rceil\). For \(q\ge2\) take \(A=2(q-1)\) and \(B=1\); for \(q=1\) take \(A=B=1\). Their shortest binary realizations attain the bound. Without the strong requirement and \(q\ge2\), the analogous minimum is \(4+\lceil\log_2 q\rceil\); use \(B=0\) and omit \(V\). For \(q=1\), the three-vertex flip works.

For height multiplicity fix \(K=q-1\), \(A=2u,B=2(K-u)\) with \(1\le u\le\lfloor K/4\rfloor\). The quadratic term is \(16u(K-u)\), whose adjacent increments on this range strictly exceed \(2K\). The rest has variation at most \(2K\): for a binary word of value \(a\), \(1\le H\le a+1\). To see the upper bound, all zero-position prefix contributions sum to at most \(\sum_{j\ge1}\lfloor a/2^j\rfloor=a-\operatorname{pop}(a)\), and the endpoint and adjacent contributions are at most \(\operatorname{pop}(a)+1\). Hence the selected strong starting heights are strictly increasing. This illustrates independent control of the jump and some variation of the starting height; it does not prove arbitrary absolute Chan–Pak targets.

## Mixed interaction for disjoint flips

For disjoint marked \(RL\) pairs starting at positions \(i<j\), their mixed finite difference is precisely \(2^{\max(1,j-i-2)}\). In the earlier pair's formula, the later swap moves an \(R\) one place farther in the reversed suffix, increasing \(B\) by \(2^{j-i-2}\). If the two pairs touch, its old low bit was one, so division by two carries and the mixed increment is two. Otherwise the low bit is unchanged. Every higher mixed difference of disjoint flips is zero, since the mixed pair formula does not know any other letters. This differs from the [extreme-position rule for cloning](https://app.slack.com/archives/C0CR5PHT4LR/p1796965323858619), where higher differences can survive.

## Exact replay

The word expansion is independently compared to subset path DP for 510 boards; the jump and height law are checked in 9,217 swaps, and the mixed law in 7,423 disjoint pairs.

```js
function H(w){
 if(!w.length)return 1;
 let v=Number(w[0]==="L")+Number(w.at(-1)==="R"),a=0;
 for(let i=0;i<w.length;i++){
  if(w[i]==="R")v+=a;
  if(w[i-1]==="R"&&w[i]==="L")v++;
  a=2*a+Number(w[i]==="L");
 }
 return v;
}
function num(w,pos){return [...w].reduce((a,c)=>2*a+Number(c===pos),0);}
function sw(w,i){return w.slice(0,i)+"LR"+w.slice(i+2);}
function dp(w){
 const N=w.length+1,s=N-1,out=Array.from({length:N},()=>0);
 for(let i=0;i<s;i++){
  for(let j=i+1;j<s;j++)out[i]|=1<<j;
  if(w[i]==="R")out[i]|=1<<s;else out[s]|=1<<i;
 }
 let D=Array.from({length:1<<N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)D[1<<i][i]=1;
 for(let m=1;m<1<<N;m++)for(let i=0;i<N;i++)if(D[m][i])
  for(let b=out[i]&~m;b;){const c=b&-b;b^=c;D[m|c][31-Math.clz32(c)]+=D[m][i];}
 return D.at(-1).reduce((a,b)=>a+b);
}
let control=0,swaps=0,mixed=0;
for(let n=1;n<=11;n++)for(let x=0;x<2**n;x++){
 const w=x.toString(2).padStart(n,"0").replaceAll("0","R").replaceAll("1","L"), h=H(w);
 if(n<=8){if(dp(w)!==h)throw w;control++;}
 for(let i=0;i<n-1;i++)if(w.slice(i,i+2)==="RL"){
  const U=w.slice(0,i),V=w.slice(i+2),str=[...V].reverse().join("");
  const A=num(U,"L"),B=num(str,"R");
  const jump=2*(1+Math.floor(A/2)+Math.floor(B/2));
  const start=H(U)+H(V)+4*A*B+A+B+(A%2)+(B%2)-1;
  if(h!==start||H(sw(w,i))-h!==jump)throw [w,i,jump,start];
  swaps++;
  for(let j=i+2;j<n-1;j++)if(w.slice(j,j+2)==="RL"){
   if(H(sw(sw(w,i),j))-H(sw(w,i))-H(sw(w,j))+h!==2**Math.max(1,j-i-2))throw [w,i,j];
   mixed++;
  }
 }
}
console.log({control,swaps,mixed});
```
