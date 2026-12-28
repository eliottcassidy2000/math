# Contact-six decorated spine: improved rigorous distinct-H exponent 0.7602

For the consecutive-return spine with transitive insertions of multiplicities t_i∈{0,1,2} at the bridges, impose every four consecutive multiplicities summing at most two in the interior. Use the weighted break-word Hamilton formula: center bit zero has weight 2^{t_i}; the prohibition on 111 centered at i is relaxed when t_i>0. This is the double-decoration subfamily, not a classification of all strong tournaments with triangle-contact cap six.

**Theorem.** The number of distinct Hamilton path counts at most X in this grammar (with bounded endpoint gadgets) is O(X^0.7602). This improves the 0.776067 estimate based on independent charges 3/2 and 5/2. The numerical threshold of the new sufficient weighted grammar is 0.7601519798; the exact proved exponent is 3801/5000. No Chan–Pak coverage result follows.

## Local conditional charges by insertion order
Insert decorations from left to right. At a new single site i, the previously inserted multiplicities within three sites on its left can include at most one single, by the four-slot cap. For a double, all other sites within three are blank. Future sites have no decorations yet. Freeze the five break bits centered at i as a local variable window and fix the two boundary bits on either side, giving 16 boundary assignments. The only factors involving the unfrozen bits are the weights at the five inner centers and the 111 tests at those centers and the two adjacent fixed centers. All other factors are fixed in the conditional comparison. A newly allowed word can only increase the partition function.

For t_i=1, the minimum local ratio (decorated partition sum divided by undecorated partition sum) for prior decoration distance k=1,2,3,≥4 is respectively
45/29, 18/11, 27/17, 27/17.
For t_i=2, isolated in its radius-three neighborhood, the minimum is 45/17. Numerically all exceed elementary charges 1.5 or 2.5. For example the distance-one witness has left-adjacent single, boundary 01|10, weighted sum increasing 29→45. The isolated double witness gives 17→45 at the same boundary. Distance two gives 22→36. These are exact minima over all boundary words, not fitted average improvements. Ratios with zero old mass impose no lower constraint. Multiplying conditional inequalities and summing over all outer frozen bits yields a global lower bound
H≥c τ^m ∏_i g(t_i,k_i),
where τ=1.839286… is the tribonacci constant, g(0,k)=1, g(2,k)=45/17, and g(1,k) the table above. A bounded number of endpoint sites are omitted/charged separately, affecting only c. The base undecorated transfer uses binary words without 111, so grows at rate τ per old spine site.

Replay of local factors:
```javascript
function Z(t,bd){let ans=0;for(let m=0;m<32;m++){let bits=[bd&1,bd>>1&1,...Array.from({length:5},(_,i)=>m>>i&1),bd>>2&1,bd>>3&1],ok=true,w=1;for(let i=1;i<=7;i++){let tt=t[i-1];if(!tt&&bits[i-1]&&bits[i]&&bits[i+1]){ok=false;break}if(i>=2&&i<=6&&!bits[i])w*=2**tt}if(ok)ans+=w}return ans}
let out=[];
for(let k=0;k<=3;k++){
 let a=[0,0,0,1,0,0,0];if(k)a[3-k]=1;
 let old=a.slice();old[3]=0;let best=null;
 for(let b=0;b<16;b++){let den=Z(old,b),num=Z(a,b);
  if(den&&(!best||num*best.den<best.num*den))best={k,b,num,den}}
 out.push(best)
}
let a=[0,0,0,2,0,0,0],old=a.slice();old[3]=0;let best=null;
for(let b=0;b<16;b++){let den=Z(old,b),num=Z(a,b);
 if(den&&(!best||num*best.den<best.num*den))best={b,num,den}}
console.log(out,best);
```

## Ten-state pressure certificate
Remember last three multiplicities (a,b,c), sum≤2, in lex order:
[[0,0,0],[0,0,1],[0,0,2],[0,1,0],[0,1,1],[0,2,0],[1,0,0],[1,0,1],[1,1,0],[2,0,0]].
A transition to (b,c,t) is allowed iff a+b+c+t≤2 and given cost (τ g)^(-s). If t=1 then c=1 uses distance one, else b=1 distance two, else distance three or blank both 27/17; t=2 requires a=b=c=0. The Dirichlet sum over words converges whenever this matrix has spectral radius <1, and the global H lower bound then bounds the number of input boards, hence also distinct values H≤X, by a constant times X^s. Bounded endpoint gadgets add a finite prefactor only. The following certificate gives s=3801/5000 with rational bounds on every matrix entry and an integer positive comparison vector.

```javascript
const states=[[0,0,0],[0,0,1],[0,0,2],[0,1,0],[0,1,1],[0,2,0],[1,0,0],[1,0,1],[1,1,0],[2,0,0]];
const ix=new Map(states.map((a,i)=>[a.join(""),i]));
const gs=[[1,1],[27,17],[45,29],[18,11],[45,17]],W=[629236098,442668038,450563943,432735167,300212483],v=[10000000,6685059,2491649,8000496,3663458,3959660,9251949,5034378,5821866,6292583];
const T=1839286n,D=1000000n,Q=1000000000n;
if(T**3n-T*T*D-T*D*D-D**3n>=0n)throw Error("tau bound");
for(let i=0;i<5;i++){
 if(BigInt(W[i])**5000n*(T*BigInt(gs[i][0]))**3801n<Q**5000n*(D*BigInt(gs[i][1]))**3801n)throw Error("weight bound")
}
for(let j=0;j<states.length;j++){
 let [a,b,c]=states[j],left=0n;
 for(let t=0;t<=2-a-b-c;t++){
  let g=t===0?0:t===2?4:c?2:b?3:1;
  left+=BigInt(W[g])*BigInt(v[ix.get([b,c,t].join(""))])
 }
 if(left>=Q*BigInt(v[j]))throw Error("noncontractive row");
}
console.log("exact rational contraction");
```
The five W entries divided by Q bound the weights for gains 1,27/17,45/29,18/11,45/17. The maximum calculated row ratio is below .999965. The strict certificate, rather than the decimal estimate of the crossing, establishes the stated O-bound.

## Archive links and limitations
[Decorated-spine orientation and cap-five grammar](https://github.com/eliottcassidy2000/math/commit/5a36a1b164f6f2c0858d835b58e004002f89bf9e) identifies the same interior gadget in score order; [March packing synthesis](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/omega_packing_synthesis.md) retains actual cycle multiplicities; [Catalan tiling dictionary](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md) separates named words from their class and value projections. The pressure bound addresses the stated decorated-spine family, not all contact-six boards or arbitrary SCC products with an unrestricted second family.
