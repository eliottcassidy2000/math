# Two outside flags are necessary and sufficient at the first failing cap

The [conditional competing-urn analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/d1cbf37cb8eb93aa9904b5ab2d243fc24076e962/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md) gives a literal counterexample to the matched-binomial bound with two outside cleared flags. Here we prove minimality at the cap where it first fails, and exhaust the positive-only one/two-flag cases for every two-site projection of the same 25-site core.

## Uniform lower bound on the number of positive flags at cap 97

The two retained sites A,B never share an eligible bucket. At cap 89 there is only one secondary prime. With no positive outside flags, any uncleared outside flags just delete possible phases, and at most one of A,B can clear. With any positive outside flag the phase is fixed; the two named clearance flags are deterministic and satisfy the equal-mean binomial comparison. So the first possible failing full cap is at least 97.

Now include 97. Allow any number of outside *uncleared* flags and at most one outside *cleared* flag at C. The negative flags delete at most 13 residues per prime if there is a positive flag. After this restriction the two phase choices remain independent uniform; there are a≥65, b≥73 remaining choices, with a≤78 and b≤86. If C is eligible at only one prime, its positive flag fixes that choice and leaves the other independent; the two retained flags are deterministic or categorical and satisfy the product bound. The case of neither prime is a zero-probability observation.

If C is eligible at both primes, the observation has N=a+b−1≤163 equally weighted pairs. To clear A,B and C with two primes, at least one of the two C-buckets must contain a retained site; each possible C-prime then determines at most one phase pair clearing both A and B. Hence J≤2 phase pairs clear both. If J>0, at least one retained site clears every time one of the C-phases is selected, so the sum M of the marginal clearance counts is at least min(a,b)≥65. The matched-binomial comparison is equivalent to 4NJ≤M², and indeed 4·163·2<65². The case with only negative flags follows directly from the two independent categorical choices (or from [Chan, Theorems 1.2–1.3](https://arxiv.org/html/2509.06273v1) for any number of retained sites). These uniform bounds concern two-site projections; no assertion is made about larger projected convex scores with one positive outside flag.

Two positive flags at cap 97 suffice. For example, require outside sites 20 and 50 both to clear. The only phase pairs modulo (89,97) are (20,50) and (50,20). The latter clears retained sites 117 and 228, the former neither. Thus actual joint clearance is 1/2 instead of the same-mean binomial value 1/4.

## Exhaustive positive-only census at cap 97

There are 87 feasible outside two-flag sets out of 91. Among all these observations and every retained pair, exactly **16** joint combinations strictly violate the bound, all with the same two-phase 1/2 versus 1/4 law. There are zero violations among the 14 one-flag observations. The census is for positive flags alone; the lower bound above also permits negative flags.

```js
const R=[2,15,20,48,50,63,68,69,102,104,105,117,119,120,123,132,140,147,159,170,183,189,194,198,204,207,209,218,222,224,228,237,257,258,288,294,300,303,308], E=[0,30,62,99,137,167,215,245,275,305,335];
const O=[20,308,2,50,194,119,104,209,218,170,257,68,224,140],K=R.filter(x=>!O.includes(x));
const rows=[];
for(let u=0;u<89;u++)for(let v=0;v<97;v++){
 if(E.some(e=>e%89===u||e%97===v))continue;
 function mask(L){
   return L.reduce((s,x,i)=>s+((x%89===u||x%97===v)<<i),0);
 }
 rows.push([mask(O),mask(K)]);
}
let feasible=0,fail=0;
for(let i=0;i<O.length;i++)for(let j=i+1;j<O.length;j++){
 let h=(1<<i)|(1<<j),S=rows.filter(([x])=>(x&h)===h).map(x=>x[1]),N=S.length;
 if(!N)continue;
 feasible++;
 const M=K.map((_,a)=>S.filter(x=>x>>a&1).length);
 for(let a=0;a<K.length;a++)for(let b=a+1;b<K.length;b++){
   const g=(1<<a)|(1<<b),J=S.filter(x=>(x&g)===g).length;
   if(4*N*J>(M[a]+M[b])**2){
      if(N!==2||J!==1||M[a]!==1||M[b]!==1)throw Error("different violation");
      fail++;
   }
 }
}
if(rows.length!==78*86||feasible!==87||fail!==16)throw Error("census");
```

The reusable distinction is between a read which restricts separate phase sets and a read which selects matchings across prime choices. This is the observation counterpart of the [last-active occupancy quotient](https://github.com/eliottcassidy2000/math/blob/2ce4ebfea29db8ae7d50a2d251009c6808584783/research/ramanujan-gilbreath-last-active-residue-occupancy-quotient.md): separately admissible residue marginals can hide cross-prime incidence. No endpoint-primality inference.
