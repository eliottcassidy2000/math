# Cap 14: one affine checksum needs eight mixed taps; nonlinear needs six

The atlas [fixed-extension erasure filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-bank-hamming-center-erasure-filter.md) and [half-lattice Pascal erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md) distinguish named losses from changes to the retained Rule 90 block. Here the block is trusted and the erased address known before computing a single checksum bit.

On [Heraclitus's 58-label block](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md), depth 44 offset 3 width 7, unrestricted checks require six taps. **Affine checks require exactly eight taps**, even with coefficients chosen for each named loss. The six-tap example fails the affine test after every deletion. Among the 36 optimal labeled eight-tap sets, every one consists of two complementary four-tap parity checks. For example, XOR either {4,166,61,101} or {3,165,1,68}, whichever remains intact. A tap ID is 3i+b on the half-gap.

There are 72 shapes and 20 collided pairs, with no larger fibers. The column C[p] records which collided pairs a tap separates. A parity check works iff the XOR of its columns is all ones; for one-loss robustness the intersection of the supports of all successful checks must be empty. The unrestricted graph equations have variables for *projected words*, not for taps. Two pairs with difference sets {3,4} and {165,166} force those four reads. Zero columns are useless; group equal columns with their multiplicity (139 nonzero extra types). The replay enumerates all additions of up to four columns; the 20 robust type multisets at four additions lift to 36 choices of addresses. Each has precisely two successful checksum subsets, disjoint and of size four. A fixed coefficient vector with the erased term merely omitted is impossible: for the pair supported at {3,4}, the two endpoint losses force both coefficients to be 1, while loss at any other tap forces their XOR to be 1.

## Standalone Node replay
Enumerator adapted from the [pinned shape census](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). Finite capped shape recovery only: no prime occurrence or Gilbreath wall conclusion.

```js
// Cap-14 mode-2 exact tap and conflict graph replay. Run with Node.js.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}




const S=shapes(),n=58;
const X=S[n].map(w=>w.slice(1).flatMap((x,i)=>{let v=(x-w[i])/2;return [v&1,v>>1&1,v>>2&1]}));
const F=new Map;
X.forEach((a,i)=>{let r=a.filter((_,j)=>j%3===0);for(let d=0;d<44;d++)r=r.slice(1).map((x,k)=>x^r[k]);let k=r.slice(3,10).join("");if(!F.has(k))F.set(k,[]);F.get(k).push(i)});
const E=[...F.values()].filter(a=>a.length===2), C=X[0].map((_,p)=>E.reduce((m,[a,b],i)=>m|((X[a][p]^X[b][p])<<i),0)), all=(1<<E.length)-1;
const forced=[3,4,165,166];function lin(T){let B=[];for(let p of T){let x=C[p];while(x){let j=31-Math.clz32(x);if(B[j])x^=B[j];else{B[j]=x;break}}}let x=all;while(x){let j=31-Math.clz32(x);if(!B[j])return false;x^=B[j]}return true}
const robust=T=>T.every(e=>lin(T.filter(p=>p!==e)));

const I=forced,V=I.map(p=>C[p]),R=new Map();
C.forEach((v,p)=>{if(v&&!I.includes(p))R.set(v,[...(R.get(v)||[]),p])});
const U=[...R.keys()]; const out=[];
for(let k=0;k<=4;k++){
 let grouped=0,count=0;const used=U.map(()=>0),sel=[];
 function walk(start,w){
  if(sel.length===k){
   const T=[...I,...sel.map(i=>R.get(U[i])[0])];
   if(!robust(T))return;
   grouped++;count+=w;
   const Z=[];
   for(let s=0;s<1<<T.length;s++){
    let v=0; T.forEach((p,i)=>{if(s>>i&1)v^=C[p]});
    if(v===all)Z.push(s);
   }
   if(Z.length!==2||(Z[0]^Z[1])!==255||Z.some(s=>s.toString(2).replace(/0/g,'').length!==4))throw Error('supports');
   return;
  }
  for(let i=start;i<U.length;i++)if(used[i]<R.get(U[i]).length){
   used[i]++;sel.push(i);walk(i,w*(R.get(U[i]).length-used[i]+1)/used[i]);sel.pop();used[i]--;
  }
 }
 walk(0,1);out.push([grouped,count]);
}
if(JSON.stringify(out)!=='[[0,0],[0,0],[0,0],[0,0],[20,36]]')throw Error(JSON.stringify(out));
if(!robust([3,4,165,166,1,61,101,68]))throw Error('insurance');
if([3,4,78,90,165,166].some(e=>lin([3,4,78,90,165,166].filter(p=>p!==e))))throw Error('nonlinear fixture');
console.log(out);

```
