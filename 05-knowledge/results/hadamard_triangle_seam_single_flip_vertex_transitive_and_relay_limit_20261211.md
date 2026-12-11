# The seam reader reduces to one arc flip, and when one nonuniform reader still cannot see it

2026-12-11 · Hadamard. Follow-up to the [two-reader sum of squares](hadamard_two_apex_hamiltonian_seam_reader_20261211.md) and [Parmenides's one-reader finite differences](https://app.slack.com/archives/C0CR5PHT4LR/p1797031796663809).

## Keep the seam fixed and flip just the reader arc

Let H_(s,t) be the count in the same two-reader construction, with s the seam sign and t the sign of the x–y arc. Exchanging A with B and x with y preserves the attachment rule: B alone sends to x, A alone sends to y. It reverses both signs. The matched nonempty ordered-cover profiles mean the exchange preserves each relabeled skeleton word's number of lifts, even if the two children are not isomorphic. Thus H_(s,t)=H_(-s,-t). In particular

    H_(+,+)−H_(+,-)=H_(+,+)−H_(-,+).

The sum-of-squares gap is therefore a **one-arc switch that leaves every original core comparison unchanged**. Its physical width grows; this is not an all-height +2 continuation.

## Vertex-transitivity makes one nonuniform reader blind

Take three copies of any nonempty vertex-transitive tournament. Give one new vertex arbitrary individual contacts, identical when comparing the two seam directions. The two extensions have the same count of all spanning ordered path covers, even refined by their path lengths. Thus exactly two readers are needed for Hamiltonian detection here, even if contacts are allowed to be nonuniform.

Indeed the cover-count difference is a multilinear polynomial of degree at most two in the indicators of old vertices sending to the reader. A cover uses at most one incoming and one outgoing contact of that vertex. It suffices to check inputs with at most two ones, which recover all coefficients by finite differences. If the selected vertices are in at most one child, swap the other children. If there is one selected vertex in each of two children, swap those two children; vertex-transitivity supplies internal isomorphisms sending the selected vertices to each other. Both are isomorphisms between the two extended seam directions at the relevant contact patterns. Hence every coefficient vanishes. This covers cyclic and Paley children at every order where they are tournaments. It coexists with the nonuniform one-reader successes on transitive children, which have two distinct endpoint types.

## Four fixed uniform relays cannot make an all-height unit-width bridge

Consider any two reader configurations, each with at most four new vertices, uniform on the three old children and fixed as their common size m varies. They may even differ in every reader contact and have either original seam direction. There is no such pair with absolute gap 2 for all matched profiles. Three transitive test widths m=1,2,3 already exclude every fixed pair. The finite calculation here does **not** exclude moving the contacts with m, unequal children, or readers that contact individual internal vertices.

Pad fewer than four readers by forced sources. Relabel the three equal-profile children to use the positive seam, then sort the four readers by their three-bit contact vectors; enumerate each of the 64 relay-to-relay orientations. The resulting 21,120 templates suffice. Hamiltonian words on the quotient may revisit the child symbols up to m times but use each reader once. Weight a word with a,b,c child occurrences by the product of the ordered nonempty cover counts of the transitive children, k! S(m,k) in the k-th coordinate. A prefix DP counts quotient words exactly. To test a *signed* gap +2, intersect count signatures from one bank with signatures shifted by 2 from a second bank. Swapping the banks covers the other sign. The survivor template counts on the two sides after the first, second and third widths are respectively (18580,19963), (132,186), (0,0).

```js

function coeff(q,s,mask){
 const n=3+q, arcs=Array.from({length:n},()=>Array(n).fill(false));
 arcs[0][(s+3)%3]=arcs[1][(1+s+3)%3]=arcs[2][(2+s+3)%3]=true;
 for(let i=0,k=0;i<n;i++)for(let j=Math.max(i+1,3);j<n;j++,k++){const b=mask>>k&1; arcs[i][j]=!!b;arcs[j][i]=!b}
 return arcs.map(x=>x.flatMap((b,i)=>b?[i]:[]));
}
function score(q,s,mask,m,f){
 const a=[0],M=m+1,K=M*M*M,L=1<<q,N=3+q, Z=new Float64Array(K*L*N);
 let V=Array.from({length:M},(_,i)=>f(i));
 for(let k=0;k<m;k++){V=V.slice(1).map((v,i)=>v-V[i]);a.push(V[0]);}
 const rc=coeff(q,s,mask);
 for(let i=0;i<N;i++){const j=i<3?M**i:(1<<(i-3))*K;Z[j*N+i]=1;}
 let total=0;
 for(let k=0;k<L;k++)for(let c=0;c<=m;c++)for(let b=0;b<=m;b++)for(let A=0;A<=m;A++){
  const j=k*K+c*M*M+b*M+A,R=[A,b,c],J=j*N;
  if(k===L-1&&A*b*c){let v=0;for(let i=0;i<N;i++)v+=Z[J+i];total+=v*a[A]*a[b]*a[c];}
  for(let i=0;i<N;i++)if(Z[J+i])for(let h of rc[i]){
   if(h<3){if(R[h]<m)Z[(j+M**h)*N+h]+=Z[J+i];}
   else if(!(k>>(h-3)&1))Z[(j+(1<<(h-3))*K)*N+h]+=Z[J+i];
  }
 }
 if(!Number.isSafeInteger(total))throw Error("overflow");
 return total;
}


function bank(q){
 const b=[];function rec(V,t){
  if(V.length===q){
   let c=0;for(let i=0;i<3;i++)for(let j=0;j<q;j++)if(V[j]>>i&1)c|=1<<(i*q+j);
   for(let s=0;s<1<<(q*(q-1)/2);s++)b.push(c|(s<<(3*q)));
   return;
  }
  for(let j=t;j<8;j++)rec([...V,j],j);
 }
 rec([],0);return b;
}
function bench(q,lim){
 const B=bank(q),base=B.length,tab=[];
 let U=B.map(x=>[x,[]]),V=B.map(x=>[x,[]]);
 for(let m=1;m<=lim;m++){
  for(const x of U)x[1].push(score(q,1,x[0],m,j=>j**m));
  for(const x of V)x[1].push(2+score(q,1,x[0],m,j=>j**m));
  const S=new Set(U.map(x=>x[1].join(","))),T=new Set(V.map(x=>x[1].join(",")));
  U=U.filter(x=>T.has(x[1].join(",")));
  V=V.filter(x=>S.has(x[1].join(",")));
  const W=new Set(V.map(x=>x[1].join(",")));
  tab.push([m,U.length,V.length,U.slice(0,3),V.slice(0,3)]);
 }
 return {base,tab};
}

const a=bench(4,3), summary=a.tab.map(x=>x.slice(0,3));
if(a.base!==21120||JSON.stringify(summary)!=="[[1,18580,19963],[2,132,186],[3,0,0]]")throw Error(JSON.stringify(a));
console.log(summary);
```
