# A quadratic-logarithmic face budget for universal triples

For \(n\) players, prescribe independently any weak ranking on each pair and each triple, using probability of rolling highest with independent fair dice. There is a simultaneous realization with \(O(n^2\log n)\) faces per die and globally distinct integer labels. The exact score offsets can be those of the [published Davis–Astra solution of Jeffries](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md): add one win for each strictly lower-ranked opponent, subtract one for each higher-ranked opponent. Its general layer bound specializes to \(O(n^3)\). This reduces that bound at arity three, not at every arity, and does not determine the optimum.

Two things make the compression possible: a triple sees at most two binary comparisons between distinct field values, and all the triples sharing one nonconstant cubic address are disjoint fibers. The top-arity switch does not require those fibers to be first.

## 1. A balanced progression with only two field coefficients

Take \(q=2^m\ge n+1\) the least such power, identify the players with distinct elements of \(\mathbb F_q\), and choose \(d\) outside their set. For each \(a,b\in\mathbb F_q\), let \(f_{a,b}(X)\) have nonconstant part \(X^3+aX^2+bX\), with constant chosen by \(f_{a,b}(d)=0\). Use a fixed binary basis of the field to number its values. Each fiber has at most three players.

Choose \(P\) the least power of two with \(P\ge m+1\). Select \(m\) distinct nonzero linear forms on \(\mathbb F_2^{\log_2 P}\). Their values on a uniformly chosen vector make \(m\) pairwise independent fair bits, i.e. a bank of \(P\) masks with XOR acting on field labels. This bank includes the zero mask. Use every mask with each of the six permutations of three local slots. An order first sorts the XOR-masked field values, then breaks ties within every fiber by its assigned slots, ordered by the selected permutation. Assign slots independently for each fiber, fixed across mask and permutation choices for that polynomial. To balance the linear index moment, duplicate the resulting list of \(6P\) choices in reverse order, obtaining \(E=12P\).

Use \(D=q^2E\) layers on any arithmetic progression, with local index \(x=b_0+q^2 e\), where \(b_0\) numbers \((a,b)\) and \(e\) runs over the doubled list. Let \(h=h_0+cx\) be the actual layer index. Each player has one face in layer \(h\), ranked globally by layer first. A square-bracket indicator \(I_{ij}\) denotes that \(i\)'s face is above \(j\)'s in the layer.

* For any fixed polynomial, the pair comparison \(I_{ij}\) averages to \(1/2\). For different values it reads just the first differing bit, and for tied values the uniform slot permutation decides. The reflected list puts each choice at a pair of \(e\)'s with the same index sum, so the weighted \(h I_{ij}\) also averages to \(h/2\) after summing over \(e\).
* For a triple, the binary trie of the distinct values has at most two branching bit *positions*, counting positions rather than vertices. Who attains the largest masked value depends only on the mask bits at those positions; proper tie-breaking in a maximal fiber is independent. Thus the conditional largest-value distribution matches that under a fully uniform \(m\)-bit XOR shift. For three distinct players \(u,v,w\), the difference vector
\[
(f(v)-f(u), f(w)-f(u))
\]
is uniform as \((a,b)\) runs over the field square. Indeed the matrix for the two differences has rows \((t^2,t),(s^2,s)\), with \(t=v-u\) and \(s=w-u\); it is invertible since \(t,s\) are nonzero and distinct. Adding the independent uniform shift makes the resulting three values independent and uniform. Thus the unweighted in-layer largest indicator, including uniform tie-breaking, averages to \(1/3\).

The layer contribution to a pair win count is \(h+I_{ij}\) and to a triple win count is \(h^2+h(I_{ij}+I_{ik})+I_{ij}I_{ik}\). This proves the whole progression balanced for every pair and triple, at every affine progression offset and stride. Slot choices can vary from one progression to the next without affecting this proof.

## 2. Pack all the work inside that progression

Use the corrected arithmetic progression arrangement of the cited proof with \(M=4\), \(H=\operatorname{lcm}(1,2,3)=6\), and four position banks: one for pair games and three for the unordered position pairs within a triple. Thus set \(F=4\cdot6\cdot4 D\), and reserve at every \(x=0,\ldots,4D-1\) the three layers \(h=l(1+4x)\) for \(l=1,2,3\). They are disjoint by residue modulo four. In each \(l\) they split into four progressions of length \(D\); the remaining layer indices split into balanced length-\(D\) progressions exactly as in the cited partition (including the unused tail within the zero residue class modulo \(l\) of \((h-l)/4\)). The signs on the three reserved layers are \(+,+,-\), which read the constant term of any affine function of \(l\).

For a pair \(S=\{i,j\}\), use the address of \((X-d)(X-i)(X-j)\) in the pair bank. Its zero fiber consists of exactly \(S\) on the player set. At the zero mask and an appropriate slot ordering put the pair first and adjacent. One signed three-layer packet transfers one win in \(S\) and changes no triple: in each triple with the pair, any third player is above the edited pair, so the swap contribution is a signed copy of \(h\), whose signed sum vanishes. A different pair uses a different address because the zero fiber is unique.

For a triple \(S\) use the address of the nonconstant part of \(\prod_{v\in S}(X-v)\), normalizing at \(d\) as above. The triple is exactly one fiber, though not necessarily the lowest one. Use a separate position bank for its chosen edited pair \(i,j\). At zero mask take two slot orders with opposite swap directions, one with the third member \(k\) below the adjacent pair and one with it above. For each of the two orders use the three-layer signed packet. Starting orientations for the \(l=3\) copy are reversed by exchanging the two players' slot assignments in that fiber; this keeps all other predecessor sets and baseline balance. The two packets cancel on the pair. For a triple containing \(i,j\) with remaining player \(z\), extracting the constant term at \(l=0\) leaves \(I_{iz}\) just before the adjacent swap (using the side below both edited players). The difference between the two local orders is one for \(z=k\), zero otherwise: all outside players stay in their own fibers. The resulting unit transfer is isolated to \(S\).

Different triples sharing an address are distinct fibers and therefore disjoint. All their required slot assignments and simultaneous swaps can coexist, even at the same phase. Adjacent swaps on disjoint pairs commute and change no cross-pair comparisons, so the win transfers add. All position banks are separate, so several edited pairs of the same triple also coexist. Starting with equal win counts and inserting the transfer from the prescribed lower player to the higher player for each strict comparison gives all weak orders, including exact ties.

The face count is \(96D=1152Pq^2=O(n^2\log n)\). The mask bank itself needs at least \(m+1\) elements for exact pairwise independence (the \(m\) signed columns and the constant column are orthogonal), not a lower bound on arbitrary dice constructions. Globally the elementary count of the words of \(nF\) player labels gives a lower bound \(\Omega(n^2/\log n)\) for universal triple rankings; the two bounds now differ by only two logarithms.

## Exact replay

This checks literal balanced progression win counts at a nonzero offset, all designated pair and triple pulse effects, and noninterference under shared layers on 3, 5, 7 and 12 players. Counts: 998 baseline score checks, 8,914 named pulse/game checks, 792 shared-layer additions.

~~~js

const parity=(v)=>{let s=0;for(;v;v&=v-1)s^=1;return s};
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
let checks=0,moments=0,parallel=0;
for(const [m,poly,n] of [[2,7,3],[3,11,5],[3,11,7],[4,19,12]]){
 const q=1<<m,d=q-1;
 function mul(a,b){let p=0;while(b){if(b&1)p^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return p;}
 const fn=(a,b,x)=>{const g=z=>mul(mul(z,z),z)^mul(a,mul(z,z))^mul(b,z);return g(x)^g(d);};
 const all=Array.from({length:n},(_,i)=>i);
 const sets=[];for(const a of all)for(let b=a+1;b<n;b++){sets.push([a,b]);for(let c=b+1;c<n;c++)sets.push([a,b,c]);}
 const P=1<<Math.ceil(Math.log2(m+1));
 let phases=[];
 for(let z=0;z<P;z++)for(const p of perms){let f=0;for(let j=0;j<m;j++)f|=parity((j+1)&z)<<j;phases.push([f,p]);}
 phases=[...phases,...phases.slice().reverse()];
 const ecount=phases.length,D=q*q*ecount;
 function order(a,b,mask,p){
   const vals=all.map(x=>fn(a,b,x)),f=new Map();
   for(const x of all){let y=vals[x];if(!f.has(y))f.set(y,[]);f.get(y).push(x);}
   return [...f.keys()].sort((x,y)=>(x^mask)-(y^mask)).flatMap(y=>p.map(j=>f.get(y)[j]).filter(x=>x!==undefined));
 }
 const stat=sets.map(T=>T.map(()=>0n));
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let e=0;e<ecount;e++){
  const [mask,p]=phases[e], O=order(a,b,mask,p),rank=all.map(x=>O.indexOf(x));
  const h=BigInt(7+11*((a*q+b)+q*q*e));
  for(let j=0;j<sets.length;j++){const S=sets[j];for(let k=0;k<S.length;k++){
     const z=S[k];let v=1n;for(const x of S)if(x!==z)v*=h+BigInt(rank[x]<rank[z]);stat[j][k]+=v;
  }}
 }
 for(const s of stat){if(s.some(x=>x!==s[0]))throw Error("baseline");
 moments+=s.length;}
 const uses=new Map(),curr=new Map();
 for(const S of sets)for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
   const [A,B]=[S[i],S[j]],third=S.find(x=>x!==A&&x!==B);
   const root=third===undefined?d:third;
   const a=A^B^root,b=mul(A,B)^mul(A,root)^mul(B,root);
   const bank=third===undefined?0:1+(i===0?j-1:2);
   const localBefore=third===undefined?[[]]:[[],[third]];
   for(const U of localBefore){
     const eps=(S.length===3&&U.length===0)?-1:1;
     let e=-1,O;
     for(let k=0;k<phases.length;k++){if(phases[k][0]!==0)continue;
         const T=order(a,b,0,phases[k][1]);
         const R=T.filter(x=>S.includes(x));
         const want=[...U,...(eps===1?[A,B]:[B,A]),...S.filter(x=>x!==A&&x!==B&&!U.includes(x))];
         if(R.every((x,j)=>x===want[j])){e=k;O=T;break;}
     }
     if(e<0||Math.abs(O.indexOf(A)-O.indexOf(B))!==1)throw Error("adjacency");
     const x=bank*D+a*q+b+q*q*e;
     const pre=new Set(O.slice(0,Math.min(O.indexOf(A),O.indexOf(B))));
     if(S.length===2&&pre.size)throw Error("pair not first");
     for(let l=1;l<=3;l++){
       const h=l*(1+4*x),key=h;
       const touched=uses.get(key)??new Set();
       if(touched.has(A)||touched.has(B))throw Error("conflicting endpoints");
       if(touched.size)parallel++;
       touched.add(A);touched.add(B);uses.set(key,touched);
     }
     for(const T of sets) if(T.includes(A)&&T.includes(B)){
       const z=T.find(x=>x!==A&&x!==B);
       const diff=[1,2,3].reduce((v,l)=>v+(l===3?-1:1)*eps*(z===undefined?1:l*(1+4*x)+Number(pre.has(z))),0);
       const k=T.join(",");const cur=curr.get(k)??0;curr.set(k,cur+diff);
     }
   }
   for(const [k,value] of curr){if(value!==Number(k===S.join(",")))throw Error("leak");checks++;}
   curr.clear();
 }
}
console.log({moments,checks,parallel});
~~~
