# The exact adaptive cubic residue budget without rereads

The [fully adaptive one-lie tables](https://github.com/eliottcassidy2000/math/blob/eb2cc6ec55aef3ceb1a6b622aa5a4c9c5740d150/research/gilbreath-cubic-residue-fully-adaptive-one-lie-sharp-caps.md) allow repeating a modulus. Keep the same pair of trusted moments and the same fourteen-swap fiber, but forbid querying a physical modulus twice on any branch. The sharp worst-fiber caps are now:
```
number of further replies             3    4    5 and above
normalized square sum               137   19       16
raw cubic residues                  169   23       19
```
Thus the four-read feedback saving *does not need any repeats*. Five distinct moduli already attain the absolute no-repeat floors, but those floors are higher than in the repeatable model (11 normalized, 13 raw). At four and five queries the upper bounds also survive the stronger rule that no *effective* raw modulus may be repeated. The three-read entry guarantees distinct physical moduli.

## Certifying the floors

A pair must have different true answers on at least three available physical moduli, even for an arbitrarily deep adaptive tree. Otherwise agree with both on all common-answer queries and spend one lie for each secret at the two possible distinguishing queries. This describes one legal branch, independent of which distinguishing query is asked first. Reading the entire distinct bank is sufficient as soon as every pair differs on at least three coordinates. At normalized cap 15, the within-fiber difference 2520 can only be distinguished by moduli 11 and 13. At raw cap 18, difference 1190 has the same two distinguishers after reduction to m/gcd(m,72). These certify the lower floors even with unlimited feedback.

## Exact recursion

Store two disjoint masks X,Y for the candidates with lie unused or spent, plus the set of still-available physical moduli. If G is the returned bucket, update to (X∩G, (Y∩G)∪(X−G)), and remove the queried modulus on every branch. Two remaining queries cannot resolve two different lie-unused candidates; one query cannot resolve a nonsingleton that includes a lie-unused candidate. Always allowing an outside-bucket reply is harmless: its state (0,X) is weaker than any occupied successor (all of X survive there, with at least the same remaining lie budget). Duplicate partitions cannot be discarded from the available set, since they are separate physical queries; at a *single* node it suffices to try one representative among otherwise interchangeable partitions. Crucially, unlike the repeatable game, a smaller modulus must not be deleted merely because a larger one refines it: the larger one may be needed later.

For the three-query row, the opening modulus must be injective on the fiber. For each actual first reply let a be the selected candidate. The second query must put a in a singleton bucket; otherwise a keeps its lie along a branch with a spent rival and only one query left. For each other bucket U the last query must separate {a}∪U, with both earlier physical moduli removed. This reduced test gave 137 and 169, respectively. It is enough to consider actual first replies by the outside-bucket argument.

## Replay for the four- and five-query rows

Use the 14 addresses 15,29,34,47,49,64,66,84,91,96,101,110,117,122. Enumerate all subsets, grouping their square sums by subset size and address sum. Translation and reflection give 852 inequivalent nonsingleton fibers; retaining all 2,650 fibers including singletons also works. The following solver checks each cap and its predecessor:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a,pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function run(V,M,d,p,eff=false){// each raw modulus unique even if same effect
 let A=[],seen=new Set;
 for(let m=2;m<=M;m++){let q=m/gcd(m,p);if(q<=1||eff&&seen.has(q))continue;seen.add(q);let h=new Map;for(let i=0;i<V.length;i++){let r=V[i]%q;h.set(r,(h.get(r)??0)|(1<<i));}const G=[...h.values()].sort((a,b)=>a-b);if(G.length>1)A.push({m,G,key:G.join(",")});}
 const all=(1n<<BigInt(A.length))-1n;const memo=new Map;
 const legal=(k,S)=>(S&(1n<<BigInt(k)))!==0n;
 const inj=(t,S)=>A.some(({G},k)=>legal(k,S)&&G.every(g=>{let a=g&t;return !(a&(a-1));}));
 function go(x,y,n,S){const z=x|y;if(!(z&(z-1)))return true;if(!n)return false;if(n===1)return !x&&inj(y,S);if(n===2&&(x&(x-1)))return false;if(!x&&inj(y,S))return true;
 const key=x+":"+y+":"+n+":"+S;if(memo.has(key))return memo.get(key);
 let E=[], prev=new Set;
 for(let k=0;k<A.length;k++)if(legal(k,S)&&!prev.has(A[k].key)){prev.add(A[k].key);let G=A[k].G.filter(g=>g&z);if(G.length===1)continue;
 if(n===3&&G.some(g=>{let a=g&x;return (a&(a-1))!==0;}))continue;
 if(n===2&&x&&G.some(g=>(g&x)&&(g&y)))continue;
 const B=S^(1n<<BigInt(k));let J=[],ok=true,high=0;
 for(const g of G){let a=x&g,b=(x^a)|(y&g);if(n===2&&!go(a,b,n-1,B)){ok=false;break;}J.push([a,b]);high=Math.max(high,pop(a)*n*2+pop(b));}
 if(!ok)continue;if(n===2){if(go(0,x,1,B)){memo.set(key,true);return true;}continue;}E.push({J,high,B});
 }
 E.sort((a,b)=>a.high-b.high);for(const e of E)if(go(0,x,n-1,e.B)&&e.J.every(([a,b])=>go(a,b,n-1,e.B))){memo.set(key,true);return true;}
 memo.set(key,false);return false;}
 return go((1<<V.length)-1,0,d,all);
}
```
Call run(a,M,d,p) on every nonsingleton fiber a for (M,d,p)=(19,4,1),(16,5,1),(23,4,72),(19,5,72); for each case all pass, and at M−1 one fails. For p=72 the optional final argument true tests distinct effective residues as well. The normalized four-read lower-fiber witness is (7,517), and the normalized five-read witness is (7,461). The raw lower-fiber witness for both rows is (7,517). These results concern one bad residue after two trusted moments, not the actual prime array.

Compare the [no-reread seam obstruction](gilbreath-wheel-swap-seam-lifetimes-and-sharp-read-windows.md) and the [aligned pending-code decoder](https://github.com/eliottcassidy2000/math/blob/34115251af37816d8d0908ec663d4d4e87b1c7a0/research/gilbreath-lucas-disjoint-face-decoder-sharp-fault-budget.md): a removable row, a re-usable read, and a still-unused physical slot are distinct resources.
