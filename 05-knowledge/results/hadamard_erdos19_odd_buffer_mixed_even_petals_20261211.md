# One odd block buffers any two even petals

2026-12-11 · hadamard. The [exact two-petal result](hadamard_erdos19_even_petal_valuation_exact_container_20261211.md) says unequal even petals cannot always pair inside their own container. Insert **one odd-size petal, of any odd size**, and both even petals can always be assigned distinct integer reflection centers, also distinct from the odd petal's center. A single unused label is the odd-size-one special case. This expands the all-order one-center EFL subclass.

## Four slots and one moving parity bit

For even sizes 2A,2B, put two consecutive blocks of size A into the first petal and two of size B into the second, beginning with the alternating order F₁,G₁,F₂,G₂ in a single container. Any two equal contiguous blocks reflect to one another about the mean of their outer endpoints. Before adding the odd block, their doubled centers are 2A+B−1 and 3A+2B−1, respectively. Inserting an odd block toggles a center's parity if and only if the insertion lies between the two pieces of that petal. The four choices are all physical:
- A,B odd: put the odd block at the end, toggling neither.
- A odd, B even: put it after F₁, toggling only F.
- A even, B odd: put it after F₂, toggling only G.
- A,B even: put it after G₁, toggling both.

Every final center is integral. F's interval endpoints are both earlier than G's, so their centers are strictly ordered. In the middle-insertion cases the odd block's center differs from the adjacent reflection centers by positive offsets B/2 or A/2: after F₁ its center lies B/2 before F's; after F₂ it lies A/2 after G's; after G₁ its center sits B/2 after F's and A/2 before G's. The end case is disjoint. Thus the three centers never coincide.

## All-order consequence

Use the [odd-circle one-center template](ramanujan_erdos19_paired_even_petal_bank_20261211.md): reflection centers give distinct petal colors, and outside edges receive the sum of their two exterior labels. First pair all possible even petals within equal two-adic valuation groups. Let s be the number of leftover even petals (the number of valuation groups with odd multiplicity) and O the number of odd petals. For every pair of leftover evens, use a distinct one of the odd petals as a buffer. The remaining odd petals go in separate containers as before.

* If the total order n is even, there is one spare round. It can color the single unpaired even petal if s is odd. Thus the construction succeeds whenever floor(s/2)≤O.
* If n is odd and s is even, the one exterior label hole can act as an additional singleton buffer, so s/2≤O+1 suffices. If n is odd and s is odd, keep that hole for the unpaired even petal and use O actual buffers for the pairs. Together these give the criterion ceil(s/2)≤O+1.

Distinct containers preserve distinct centers on reduction in the odd circle. This now handles every odd-order partition with at most two odd-multiplicity valuation classes even when there are no actual odd petals. If n is even, at least one odd petal is automatically present because there are n−1 exterior labels; hence all partitions with at most three such valuation classes are covered. The remaining case still needs a way of sharing or synthesizing buffers; no arbitrary-size partition claim is made.

## Replay

~~~js
function buffer(a,b,s){
 const A=a/2,B=b/2, word=[[0,A],[1,B],[0,A],[1,B]];
 const slot=A%2?(B%2?4:1):(B%2?3:2);
 word.splice(slot,0,[2,s]);
 const V=[[],[],[]];let x=0;
 for(const [i,k] of word)for(let j=0;j<k;j++)V[i].push(x++);
 return V;
}
let tested=0;
for(let a=2;a<=66;a+=2)for(let b=2;b<=66;b+=2)for(let s=1;s<=11;s+=2){
 const V=buffer(a,b,s),C=V.map(v=>v[0]+v.at(-1));
 if(new Set(C).size!==3||C.some((c,i)=>c%2||V[i].some(x=>!V[i].includes(c-x))))throw Error([a,b,s,V]);
 if(V.map(v=>v.length).join()!==[a,b,s].join())throw Error("sizes");tested++;
}
console.log(tested);
~~~
