# The signed bit at the first odd dyadic apex

Use a local consecutive-prime window starting at odd prime P; initialize the nonnegative row by half-offsets a_j=(p_j−P)/2. Every positive-depth entry is exactly half of the corresponding absolute difference on the original prime window. The first odd apex means the first depth k at which the leftmost **normalized** entry is odd. This is not Gilbreath's global prime-2 boundary.

## The extra information

Write β(x)=floor(x/2) mod 2. For an absolute-difference gate with inputs x,y define ε(x,y)=1 if the inputs have opposite parity and their even member is larger, and zero otherwise. Then

```
β(|x−y|) = β(x) XOR β(y) XOR ε(x,y).
```

Indeed with equal parities the difference is even and its sign is invisible modulo four. For opposite parities, odd minus even has second bit β(x) XOR β(y); reversing that odd difference flips its second bit. Alongside the ordinary XOR parity evolution, the second bit is therefore a Rule 90 evolution with an added sign bit at each mixed-parity gate. On the one-sided shrinking board, the kernel from a bottom address j to depth k is C(k,j) modulo 2. The same coefficients apply to each intermediate source at its remaining depth.

At the first odd left apex k, a_0 through a_(k−1) are even and a_k is odd. This follows from the parity recursion: at depth i, after a_0 through a_(i−1) are even, the last Pascal coefficient is one, so left parity equals a_i mod 2. Conversely that bottom parity pattern suffices. Inside this apex cone the odd entry is therefore always at the right boundary of the row. Exactly one gate per level has mixed parity, and each has only one directed path to the chosen apex. Consequently the only new bit, once the initial mod-four data are known, is the XOR of those k named comparisons. For k=2^r, Rule 90 makes the initial second-bit contribution just β(a_0) XOR β(a_k). If the two possible odd heights are 1 and 3, that one comparison parity distinguishes them. It does not distinguish arbitrary odd heights in the same residue class modulo four.

## Actual primes, fixed span, same prior heights

| Start | Consecutive prime window | Half-offsets | Left apex at depths 1–4 | Mixed-gate ε at depths 1–4 |
|---|---|---|---|---|
| 3037 | 3037, 3041, 3049, 3061, 3067 | 0,2,6,12,15 | 2,2,0,**1** | 0,1,0,0 |
| 757 | 757, 761, 769, 773, 787 | 0,2,6,8,15 | 2,2,0,**3** | 0,0,0,0 |

Both have actual span 30, identical half-offsets modulo four, identical earlier left heights, and identical bottom and final mixed-gate comparison bits. They actually agree in the raw prime residues modulo eight as well. Only the depth-two comparison on the marked right boundary changes. Thus the preceding left heights, the full mod-four starting tape, and even the sign at the final gate do **not** determine the odd height. The conflict survives true consecutivity, not merely wheel admissibility.

This is the smallest possible dyadic depth and span **with these promises**. At depths one and two, equal span and equal earlier left heights determine every input, hence the whole apex. At depth four, use the [prime-wheel admissibility dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) only as a necessary filter: any five-prime packet starting above 5 must miss some residue mod 3 and mod 5. Enumerate all strictly increasing half-offsets with span at most 15, taking the common earlier heights and mod-four word as part of the key. No smaller span allows one height-1 and one height-3 packet with the same key. At span 15 there is exactly one collision key. Starts 3 and 5 have odd normalized depth-one left entry and are not exceptions. Direct trial division checks all primes and all intervening composites in the displayed windows.

The minimum concerns local, address-preserving observers. It imposes no positivity or upper bound at the global prime-2 boundary.

## Replay

```js
console.log((()=>{
function trace(v){let row=v.slice(),left=[],flags=[];
  while(row.length>1){const next=[];for(let i=0;i+1<row.length;i++){const a=row[i],b=row[i+1];next.push(Math.abs(a-b));if((a-b)&1){const even=(a&1)?b:a,odd=(a&1)?a:b;flags.push(+(even>odd));}}row=next;left.push(row[0]);}
 return {left,flags};
}
const minPrime=(n)=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function packet(p){const q=[];for(let n=p;q.length<5;n++)if(minPrime(n))q.push(n);return q;}
const key=(a,L)=>[a.at(-1),a.map(x=>x%4).join(""),L.slice(0,-1).join(",")].join("/");
const verify=(a,t)=>{if(t.left.slice(0,-1).some(a=>a&1)||![1,3].includes(t.left.at(-1)))return false;return true;};
function countSpan(l){
 const boxes=new Map();let eligible=0,collisions=0;
 for(let a=1;a<l;a++)for(let b=a+1;b<l;b++)for(let c=b+1;c<l;c++){
   const v=[0,a,b,c,l];if([3,5].some(p=>new Set(v.map(x=>2*x%p)).size===p))continue;
   const t=trace(v);if(!verify(v,t))continue;
   eligible++;const k=key(v,t.left),old=boxes.get(k)||0,h=t.left.at(-1)===1?1:2;
   if((old|h)===3&&old!==3)collisions++;
   boxes.set(k,old|h);
 }
 return [l,eligible,collisions];
}
const source=[3037,757].map(packet),V=source.map(a=>a.map(p=>(p-a[0])/2)), R=V.map(trace);
if(source[0].join()!=="3037,3041,3049,3061,3067"||source[1].join()!=="757,761,769,773,787")throw source;
if(key(V[0],R[0].left)!==key(V[1],R[1].left)||R.map(t=>t.left.join()).join(":")!=="2,2,0,1:2,2,0,3"||R.map(t=>t.flags.join()).join(":")!=="0,1,0,0:0,0,0,0")throw R;
const table=Array.from({length:12},(_,i)=>countSpan(i+4));
if(table.slice(0,-1).some(x=>x[2])||table.at(-1)[2]!==1)throw table;
if([3,5].map(packet).some(a=>(a[1]-a[0])%4===0))throw "small start";
return {source,V,R,table};
})());
```
