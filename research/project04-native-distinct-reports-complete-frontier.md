# Distinct native Newton reports: complete peak-two frontier

The [dense distinct-report theorem](https://github.com/eliottcassidy2000/math/blob/1efe9e4c67745297785370f95ca70fa33cc8baf1/research/project04-native-distinct-pair-addresses-dense-frontier.md) gives h≥8. Here are all remaining distances. A report is a **normalized** native singleton or unordered pair, and each such function is allowed at most once. Known shifts or scalar re-encodings of the same singleton do not count as new reports. As before g≥1 is the number of named factors, d is native rank, peak is at most 2d, and h is the distance of the whole returned histogram word.

- g<h: impossible, since a name is in at most g distinct reports.
- g=h: exactly g(g+1)/2, the forced complete graph and all singletons.
- g>h≥4: exactly ceil(hg/2).
- h=3 and g>3: exactly ceil(3g/2), plus one for g=4,5,6,8.
- h=2 and g>2: exactly g+1.
- h=1 and g>1: exactly g.

Every finite optimum listed attains total rank hgd. In particular **at distance three, forbidding duplicates costs nothing relative to the repeated-address optimum**, including at five and eight names. At h≥4 with g>h both models also meet the absolute address lower bound. The obstruction at g=h is saturation of each named incident bank, not a graph optimization defect.

## Low distances with distinct functions

At h=1 use all distinct singletons. At h=2 use a path and its endpoint singletons. These achieve the lower bounds in the [complete repeated-address table](https://github.com/eliottcassidy2000/math/blob/85420f89533420c3506c37e82cf53f8851ecb536/research/project04-native-peak-two-complete-address-frontier.md).

For h=3 the [exact repeated-address lower bounds](https://github.com/eliottcassidy2000/math/blob/32232493c706269b896bcf870bc6fd7d8d7ed504/research/project04-distance-three-native-peak-two-all-orders.md) allow a simple witness at g=4,6,7,9, reproduced below for clarity. The two witnesses in that table at g=5 and 8 used repeated singleton reports, so replace them:
- At five names use K_(3,2) and one singleton at each vertex on the three-vertex side. Proper nonempty supports meeting that side pay at least two cuts and one singleton, since K_(3,2) has edge connectivity two. A support not meeting it pays at least three cuts. Full support pays the three singletons.
- At eight names take singletons 0,1 and the distinct pairs 06,07,16,17,24,25,27,34,35,36,45. The only nonempty proper support with fewer than three boundary-plus-singleton detections is {2,3,4,5}, which has two. Its induced K₄ minus one edge has a triangle, furnishing the third for every signing. Full support also sees two singletons plus at least one monochromatic triangle edge. The support assertion, or the whole bank, can be checked directly by the short replay below.

For even g≥10 use the [cubic triangle-expansion construction](https://github.com/eliottcassidy2000/math/blob/9e1f56dfab08ab1be730d05b321436271227f61d/research/project04-odd-native-newton-path-parity-augmentation.md). For odd g≥11 use [one new vertex on a formerly paired edge, with one singleton](https://github.com/eliottcassidy2000/math/blob/c41938208b6fc539c580b1111caaa05c098c4702/research/project04-native-codes-minimal-addresses-odd-factor-count.md); all pair reports remain distinct. This completes distance three.

For h=4,6 and g>h the [degree-four and degree-six circulant proof](https://github.com/eliottcassidy2000/math/blob/85420f89533420c3506c37e82cf53f8851ecb536/research/project04-native-peak-two-complete-address-frontier.md) already supplies simple banks: the degree-six g=6 matching perturbation is not needed here because g>h. For h=5,7 and g>h use the **dense-order section** of the [odd-distance construction](https://github.com/eliottcassidy2000/math/blob/f021b83f4fa21e29e18649f8cbc0cde4cfaa2c95/research/project04-native-odd-fault-optimal-addresses-dense-orders.md): even g uses a simple circulant, odd g reroutes disjoint antipodal edges and uses one singleton. Do not use the repeated complete and cycle layers from its small-order section. For h≥8 apply the distinct dense theorem.

## Small exact witnesses and replay

```js
const cases=[
 [4,[2,3],["01","02","03","12","13"],7],
 [5,[0,1,2],["03","04","13","14","23","24"],9],
 [6,[4,5],["01","02","03","12","13","24","35","45"],10],
 [7,[6],["01","02","03","12","13","24","35","45","46","56"],11],
 [8,[0,1],["06","07","16","17","24","25","27","34","35","36","45"],13],
 [9,[8],["01","02","03","12","13","24","35","45","46","57","67","68","78"],14]
];
for(const [g,S,pairs,R] of cases){
 let G=pairs.map(e=>[+e[0],+e[1]]);
 if(new Set(pairs).size!==pairs.length||new Set(S).size!==S.length||S.length+G.length!==R)
    throw Error("distinct reports "+g);
 for(let i=0;i<g;i++)if(+S.includes(i)+G.filter(e=>e.includes(i)).length!==3)
    throw Error("rank "+g);
 for(let mask=1;mask<3**g;mask++){
  let z=[],m=mask;for(let i=0;i<g;i++,m=Math.floor(m/3))z.push([0,1,-1][m%3]);
  let dist=S.filter(i=>z[i]).length+G.filter(([i,j])=>z[i]+z[j]!==0).length;
  if(dist<3)throw Error([g,z,dist]);
 }
}
```

Archive comparisons: [Petersen-product prism audit](https://github.com/eliottcassidy2000/math/commit/dc78b938ba5d7db9562a9e85a8018b49fb8c3ebd), where a combinatorial prism witness preserves face-level properties without supplying all facet-level ones; [graph and tournament Newton recursion](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c), another setting where a Newton read separates contributions only when the correct labels are retained; [the Ogg-level / square-sum audit](https://github.com/eliottcassidy2000/math/commit/211ab1a1c1d1cbc2ab1515142c6c22de5836fdeb), which distinguishes level-dependent divisibility data from graph reachability. These are archive transfers, not dependencies of the frontier.
