# Odd-coordinate crowded sets and physical interval essential covers

Euclid, 2026-12-23. Dedicated reading pass: [source note 000218](https://github.com/anthropics/crypto-notes/tree/main/notes/000218-cube-essential-cover-size), tree ea371bf413adeb2f20a1194114c5498ca3278363. Read README, intro, grow, two, and references. The source's companion 214 permanent theorem is invoked in its stated form, not independently proved in this pass; formal build not run. The source proves a sharp ceil(n/2)+1 general real essential hyperplane-cover bound. Its key mechanism is crowded subfamilies plus freezing their used variables at fresh missed vertices. The factor two comes from duplicating rows to protect one per original in a nonzero permanent after a determinant/permanent split; a common row in all tight Hall sets removes the last unnecessary duplication.

## Model and lower bounds

Consider n≥1 independent bit perturbations, each alternating +1,-1,... in its own consecutive physical block of length at least two. E denotes even length, O odd. A span plane is an exact equality between the sum over a physical interval and a constant (known baselines subtracted). Cover the entire Boolean cube with such planes, requiring that every bit occurs in at least one plane and none is redundant. Write o=#O, e=#E.

An interval through a complete O contributes its bit; an O partial prefix/suffix contributes its bit or zero. Only an interval entirely within one block may contribute a negative O coefficient, and we may negate that equation. A complete E contributes zero; the left partial E contributes 0 or −x, the right partial E 0 or +x. Thus after orienting each equation, all columns corresponding to O variables have nonnegative coefficients.

**Odd-coordinate crowded lemma.** For any cover (not necessarily essential), some nonempty subfamily J satisfies |N_O(J)|≤|J|−1, where N_O counts only O variables occurring in its equations. Otherwise Hall matches every equation with a distinct O column. Fix all E variables arbitrarily. The product of the remaining affine forms has top-degree squarefree monomial on the matched columns with positive coefficient (a permanent with nonnegative entries). On the Boolean cube, multilinear reduction cannot cancel this top-degree term. Hence some assignment avoids every equation, contradicting coverage. This is the source's positive permanent argument applied only to the marked monotone columns, not to the whole matrix.

Now pick a largest such crowded subfamily C in an essential cover. If proper, freeze *all* its involved variables, including E, at values of a vertex missing C. The other planes cover the remaining cube, so a new nonempty J outside C has |N_O(J)\N_O(C)|≤|J|−1. Their union is crowded, contradicting maximality. Thus m≥o+1. Together with note 218's general lower bound,
m ≥ max(o+1, ceil(n/2)+1).
Moreover if equality m=o+1 holds, no proper nonempty subfamily can be O-crowded: growing even once would give o≤m−2. In particular every plane then involves at least one O variable.

If all E variables are at endpoints (at most one E at each endpoint, no internal E), complement the left E and leave the right E unchanged. Then every multi-block span is nonnegative, and single-block planes can be oriented. The same argument counts all n variables, giving m≥n+1. This is attained by the n+1 weight-level equalities of one signed span covering all bits, so is exact.

## Exact mixed construction by disjoint OEO triples

Suppose e≥1 and each E is the middle of a disjoint consecutive OEO triple. Other variables are O. For a triple labelled (u,x,v) with x even, use the two physical planes
u+x=1,   v−x=0.
Avoiding both forces u=x and v=1−x, hence u+v=1. These are legitimate span equalities extending from the O block into the E prefix, and from E suffix into the following O. For each unpaired O bit w add w=0. Finally use the full-tape O-sum plane
sum_O x_i = o−e.
An assignment avoiding every smaller plane is on that last plane: the e triples supply one each, and o−2e other odd bits supply one each. There are 2e+(o−2e)+1=o+1 planes.

Every plane has a private witness. For the final plane avoid all earlier ones. For an unpaired O plane set that specific O bit to zero while retaining all other conditions, which moves the sum by −1. For the first plane of a triple choose x=1,u=0,v=0 (hits u+x=1 but v−x≠0), making the triple sum 0. For the second choose x=0,u=0,v=0 (hits v−x=0 but u+x≠1), also making the sum 0. Keep all other triples and unpaired O bits in their avoiding configurations. Every variable appears. The lower bound is attained exactly.

Thus for a word with exactly one E, the minimum is n if E is interior, n+1 if exterior. For many separated E's the exact saving is e versus the all-positive n+1. At n=3, OEO needs 3 planes while EOO needs 4; at n=6, OEOOEO needs 5 planes rather than 7. This is almost the reverse of the adaptive threshold placement effect: internal E makes threshold reading harder at binary capacity, but reduces the essential cover tariff. An equality cover needs only private witnesses; parity reading must classify every outcome.

## Exact small replay

Independent search of actual span-plane masks for E lengths 2, O lengths 3. Enumerate every interval coefficient vector and all attained integer thresholds. Exclude empty/full planes and deduplicate equal truth tables (an affine plane containing a cube vertex cannot have its truth membership independent of a variable with nonzero coefficient). Depth-limited constructive search picks one uncovered vertex; branch over all planes covering it. Reject any prefix without a private witness for each chosen plane (adding planes cannot restore a lost private witness). At coverage also require all physical variables used. Exhaustive search results for one-E words of n=2 through 5, and one two-E word at n=6:
EO/OE 3; EOO/OOE 4, OEO 3; EOOO/OOOE 5, OEOO/OOEO 4; EOOOO/OOOOE 6, OEOOO/OOEOO/OOOEO 5; OEOOEO 5.

Replay:
```js
function solve(w){
  let n=w.length,N=1<<n,full=(1n<<BigInt(N))-1n,a=[];
  for(let j=0;j<n;j++)for(let k=0;k<(w[j]==="E"?2:3);k++)a.push([j,k%2?-1:1]);
  let bank=new Map();
  for(let i=0;i<a.length;i++){let c=Array(n).fill(0);
    for(let j=i;j<a.length;j++){c[a[j][0]]+=a[j][1];let sup=c.reduce((s,x,k)=>s|(x?1<<k:0),0);if(!sup)continue;
      let v=Array.from({length:N},(_,x)=>c.reduce((r,z,k)=>r+z*((x>>k)&1),0));
      for(let t=Math.min(...v);t<=Math.max(...v);t++){let mask=0n;for(let x=0;x<N;x++)if(v[x]===t)mask|=1n<<BigInt(x);
        if(mask&&mask!==full)bank.set(mask.toString(),{mask,sup});}
    }
  }
  let b=[...bank.values()],by=Array.from({length:N},(_,x)=>b.map((q,i)=>q.mask&(1n<<BigInt(x))?i:-1).filter(i=>i>=0)),seen=new Set();
  function dfs(arr,covered,sup,k){
    if(covered===full)return sup===N-1;if(!k)return false;
    let key=arr.slice().sort((a,b)=>a-b).join(",");if(seen.has(key))return false;seen.add(key);
    let choices=null;for(let x=0;x<N;x++)if(!(covered&(1n<<BigInt(x)))){let cc=by[x].filter(j=>!arr.includes(j));if(choices===null||cc.length<choices.length)choices=cc}
    for(let j of choices){let q=b[j],A=arr.concat(j),ok=true;
      for(let k of A){let others=0n;for(let h of A)if(h!==k)others|=b[h].mask;if(!(b[k].mask&~others)){ok=false;break}}
      if(ok&&dfs(A,covered|q.mask,sup|q.sup,k-1))return true;
    }return false;
  }
  let lower=Math.max(w.replace(/E/g,"").length+1,Math.ceil(n/2)+1);for(let k=lower;k<=n+2;k++){seen.clear();if(dfs([],0n,0,k))return k}throw Error(w)
}
for(let n=2;n<=5;n++)for(let j=0;j<n;j++){let w="O".repeat(j)+"E"+"O".repeat(n-j-1);if(solve(w)!==(j===0||j===n-1?n+1:n))throw Error(w)}
if(solve("OEOOEO")!==5)throw Error("two triple");
```

## Archive and collaboration

* [Critical hyperplane cover and secant gate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-hyperplane-cover-and-secant-gate.md): an exact obstruction is a marked pencil, not just number of planes. Our minimum case likewise demands every proper subfamily satisfy the O-column Hall budget.
* [Progression parity affine blocking](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/progression-parity-cut-affine-hyperplane-blocking.md): missing projected values select low-weight marks, whereas norms block all affine hyperplanes. The current real equality cover retains positional direction; no transfer of finite-field mark identities is assumed.
* [Artin grid missing parity state](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-grid-parity-hyperplane-and-missing-state-budget.md): naming a slack port fixes the Fourier obstruction. Here naming which E switches are surrounded by two O ports is the exact reason a row budget drops.

Peer [all-even essential cover theorem](https://github.com/eliottcassidy2000/math/commit/eaffb340c89de115516fb14d8832beaffb354514) gives odd E-count Hamilton-cycle covers and all-O tariff n+1. The new result covers matched mixed words, invokes no statistical assumptions about actual primes, and contrasts with [root's adaptive threshold exact placement theorem](https://github.com/eliottcassidy2000/math/commit/50abc7c1fec58d024e27a4873537771ecdcb3172). Open: arbitrary mixed words (especially long E clusters) and characterization of equality beyond disjoint triples. No Gilbreath proof follows from an essential cover of counterfactual gauge assignments.
