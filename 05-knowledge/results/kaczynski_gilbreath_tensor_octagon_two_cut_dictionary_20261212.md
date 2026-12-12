# Two cut dictionaries give the exact tensor octagon count

This is an independent short census of [Gauss's all-rank octagon classification](https://github.com/eliottcassidy2000/math/commit/a2d0d31273625e09345c29758eb92fb61fb0dd44) and Euler's 3^4 census. It does not enumerate eight-sets. The three classes can be read from which cuts have shape 2+2+4 versus 2+3+3. A marked 2+2+4 cut has a three-letter omitted-decomposition dictionary; a marked 2+3+3 cut has a triangular prism of admissible completions. As elsewhere, these are identities of comparison flags, not arithmetic comparisons.

## Reducing to the active coordinates

A flag is a nonzero pure binary tensor; identify it with its ternary factor word. A chord is a pair at Hamming distance one. We use the [four-point and rank-two tensor facts](hadamard_gilbreath_ternary_flag_tensor_weight_and_hexagons_20261212.md): every distinct zero-sum quartet has a chord splitting it into two triangles on two factor lines; a pair differing in at least three factors has a unique two-term decomposition; one differing in two factors has the three decompositions of a nonsingular 2 by 2 binary matrix. A coordinate constant in a nonpure tensor T must be constant, with that same factor, in any two-term pure decomposition: on flattening at it, different coordinate factors would force equal residual pure tensors, making T pure.

Slice a chordless zero-sum eight-set on a varying coordinate. The three tail sums must equal some W. If only two symbols occur, both slice sums vanish, so the smaller slice would be a chordless relation of size at most four, impossible. Singleton slices cannot occur: the other two sizes would be 1 and 6, 2 and 5, or 3 and 4. Respectively they force identical singleton tails, a pair summing to a pure flag, or a zero-sum quartet of three tails and W. In the last case a chord lies within the triple, since the quartet splits into two legal pairs. Thus the cuts are 224 and 233, and W is the nonpure sum of the two flags in a double slice. Tails in different slices cannot repeat, since repeated tails would give a chord.

**224.** Two disjoint pair decompositions force exactly two varying tail factors in W. On any extra varying factor in the four-tail slice, expand using symbols e0,e1,e0+e1, with e0 the frozen factor of W. The sums A1,A2 of the latter two symbol classes must be equal. If one is zero and the other class nonempty, that class would need a chordless zero sum of size at most four. If both are nonempty, 1+1 gives a chord, 1+2 gives a chord within the pair, and 1+3 forces W pure (A0 is empty). Thus only 2+2 is possible. Each of those two pairs separately decomposes W, freezing all other extra factors. There must be one extra factor: with only the two factors of W, a 3 by 3 array holds at most three mutually chordless tails. In total exactly four factors vary.

**233.** A triple slice cannot vary in any factor frozen by W: the same A1=A2 test, now with just three terms, always forces either a chord or impossible zero sum. Also the pair together with either triple gives a distinct five-term cancellation. A five-term cancellation has a chord (split a varying coordinate into three nonempty classes; 3+1+1 repeats a tail and 2+2+1 forces a pair to sum to a pure tail; with two symbols one class has an impossible one- or two-term zero sum). Collapse the chord to its third flag. The resulting quartet varies in two factors, so the original five-term set varies in at most three. Thus the pair defining W differs in at most three axes. If in just two, a chordless triple is a permutation transversal of the 3 by 3 array. The six permutation transversals have six different nonsingular tensor sums: normalize one transversal to the diagonal, whose sum is invertible, and apply the six invertible changes of basis on the first factor. So W cannot have two distinct triple completions. Exactly three tail factors vary, and again the eight-set uses exactly four.

## Counting without an eight-set search

Fix an active axis in a four-factor chart.

* **224**: choose the quadruple's symbol (3 choices), the extra tail axis (3), its frozen symbol in the two doubles (3), and a nonsingular binary matrix W (6). Assign different members of its three unordered decompositions to the two ordered double symbols (6), then different members to the ordered two extra-axis symbols in the quadruple (6). These choices automatically give a chordless set: duplicate tails in the same extra-axis label are excluded by the distinct decompositions, and between the two groups the distinguishing axis plus the extra axis both change. The count is 5,832. In a canonical W, label the decompositions (00,11), (02,21), (12,20). If the two chosen decomposition-pairs omit the same member, all four axes are 224; otherwise exactly two are. This follows by counting the symbols in the two displayed slots, or the 36 choices below. Exactly one third are in the all-224 class.
* **233**: choose the double's symbol (3) and its pair of tails at distance three (108). Normalize the latter to 000,111. The six compatible single-triple completions are
    
      002 021 211     002 121 201     012 020 211
      020 112 210     102 121 200     112 120 200
    
  In the given order, disjointness is a triangular prism. Its faces are {1,4,5} and {2,3,6}; the spokes are 1–6, 4–2, 5–3. An ordered edge chooses the remaining two symbol slices, so there are 18 choices. This is another 5,832. The six directed spokes yield all-233; the twelve directed face edges yield two axes of each type.

This gives exactly 1,944 all-224, 1,944 all-233 and 7,776 mixed in a four-factor chart. In a block with s factors each relation has a **unique** active chart; multiply by binom(s,4)·3^(s−4). In the depth-123 block (s=5) the breakdown is **29,160 / 116,640 / 29,160**. The prism and the omitted-member test provide a way to identify the class from a single marked cut without testing global isomorphism.

## Tiny dictionary replay


```js

const hd=(a,b)=>[...a].filter((v,i)=>v!==b[i]).length;
const t=s=>[...s].reduce((a,v,i)=>((v!=="1")?a:0)^((v!=="0")?a<<(1<<i):0),1);
const X=Array.from({length:27},(_,i)=>i.toString(3).padStart(3,"0"));
const U=[],W=t("000")^t("111");
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++){
 const A=[X[a],X[b],X[c]];
 if(!A.includes("000")&&!A.includes("111")&&hd(A[0],A[1])>=2&&hd(A[0],A[2])>=2&&hd(A[1],A[2])>=2&&!(W^t(A[0])^t(A[1])^t(A[2])))U.push(A);
}
const shape=Q=>[0,1,2,3].map(j=>[0,1,2].map(v=>Q.filter(w=>+w[j]===v).length).sort().join("")).sort().join("/");
const pre=(p,X)=>X.map(x=>p+x),H={};
function add(Q){if(new Set(Q).size!==8||Q.some((v,i)=>Q.slice(i+1).some(w=>hd(v,w)<2))||Q.reduce((z,w)=>z^t(w),0))throw Error("not chordless");const k=shape(Q);H[k]=(H[k]||0)+1;return k;}
const D=[["00","11"],["02","21"],["12","20"]];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)for(let k=0;k<3;k++)for(let l=0;l<3;l++)if(k!==l){
 const s=add([...pre("00",D[i]),...pre("10",D[j]),...pre("21",D[k]),...pre("22",D[l])]);if((i+j===k+l)!==(s==="224/224/224/224"))throw Error("omission");
}
if(U.length!==6)throw Error("dictionary");
const E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(U[i].every(x=>!U[j].includes(x))){
 const s=add(["0000","0111",...pre("1",U[i]),...pre("2",U[j])]);E.push([i+1,j+1,s==="233/233/233/233"]);
}
if(E.length!==9||H["224/224/224/224"]!==12||H["224/224/233/233"]!==30||H["233/233/233/233"]!==3)throw Error("counts");
console.log({U,E,H});

```
