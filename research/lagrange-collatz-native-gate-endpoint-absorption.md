# Endpoint absorption for the all-lift Collatz gate

The [all-lift compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1798186130947379) and [its lexicographic sweep](https://app.slack.com/archives/C0CR5PHT4LR/p1798186169590269) keep minimum inverse duration and maximal carry. There is a separate exact reduction in how often those tables have to be queried.

## Endpoint lemma

Use the shortcut map (odd branch (3x+1)/2, even branch x/2). Start odd and evaluate at odd native endpoints. Write one endpoint as y=(3^p n+B)/2^s and a later one as Y=(3^q y+D)/2^t. An inverse witness at y has form x=(2^h y-C)/3^k, with k<=p. It is admissible on the native ray and improves its affine start if 2^h 3^(p-k)<2^s or, at equal slope, C>B (then necessarily k=p and h=s, by coprimality).

Follow the same witness to the later endpoint by prepending, in reverse order, the actual intervening suffix. It has depth k+q, duration h+t and carry 2^h D+3^q C. The new native parameters are p+q,s+t,3^q B+2^s D. The slope comparison is literally the previous one multiplied by 2^t. In the tie case h=s, and the new carry excess is exactly 3^q(C-B). The concatenated word is valid on the finer native ray: reversing its specified suffix recovers y there, and the earlier witness was valid for all such lifts. A minimizing-duration/maximal-carry table can only improve the composed witness.

Thus up to a native endpoint with at most K odd steps, all earlier k<=p all-lift queries can be deferred to that endpoint, with exactly the same union of rejections (because the endpoint is itself in the original union). At K=14 this removes all repeated earlier table tests on a fixed terminal rail. More generally a witness at depth k transports across q odd steps if k+q<=K. Beyond that budget a single terminal query need not suffice. This does not suppress direct-descent checks, different ternary overlays, or the need to know the rail's terminal endpoint.

## Generate the terminal candidates backwards

At fixed p<=K and terminal residue r modulo 3^p, surviving the k=p row requires the native word itself to have minimum duration and maximal carry among words of depth p. There is exactly one such word: fixed duration and carry give the same affine function of every admissible y, and for any sufficiently large odd y in r that yields a single start and hence its unique deterministic path. Consequently one can generate these candidates from the inverse table instead of generating every dyadic prefix; for fixed p there are at most 2*3^(p-1) terminal rails from that row over all durations. This is a candidate bound, not a counterexample density. The remaining k<p tests and other gates still apply.

## Replay

Independent finite replay uses plain reverse recursion rather than the circular sweep. A unit target has an admissible next unit predecessor with exponent at most 4, by inspecting exponents modulo 6, and the last exponent need be at most 2; a minimizing depth-k word therefore has total cost at most 4k-2. The replay checks 16,224 odd endpoints from the odd starts below 4096, stopping at eight odd steps or duration 23. All 10,258 cases with an earlier rejection still reject at the current endpoint; no contrary case. The 1,475 encountered canonical keys had no carry alias; uniqueness follows from the argument above, not that census.

```js
console.log(Function("\nconst K=8, P=[1], tabs=[[[0,0]]];for(let k=1;k<=K;k++){\n const M=3*P[k-1];P.push(M);const C=Array.from({length:M},()=>[Infinity,0]);let w=1;\n for(let e=1;e<=4*k-2;e++){w=2*w%M;for(let r=w%3;r<M;r+=3){\n const z=((w*r-1)%M+M)%M/3;\n const [h,B]=tabs[k-1][z];if(!Number.isFinite(h))continue;\n const j=h+e,b=2**h+3*B;\n if(j<C[r][0]||(j===C[r][0]&&b>C[r][1]))C[r]=[j,b];\n }}tabs.push(C);\n}\nfunction gate(y,p,s,B){for(let k=1;k<=p;k++){const [h,C]=tabs[k][y%P[k]];if(!Number.isFinite(h))continue;const a=2**h*P[p-k],b=2**s;if(a<b||(a===b&&C>B))return true;}return false;}\nlet boards=0,early=0,absorbed=0,failed=0,lookupPrefix=0,lookupFinal=0,canonicalChecked=0,aliases=0;\nconst hist={};\nfor(let n=1;n<4096;n+=2) {\n let y=n,p=0,s=0,B=0,ever=false,prior=false,calls=0;\n while(p<K){if(y%2===0)throw Error(\"odd\");B=3*B+2**s;y=(3*y+1)/2;s++;p++;\n while(y%2===0){y/=2;s++;}\n if(s>23)break;\n const g=gate(y,p,s,B);if(ever&&!g)failed++;\n if(s<=18){const key=p+\":\"+s+\":\"+(y%P[p]); const h=hist[key]??(hist[key]=new Set());const [j,C]=tabs[p][y%P[p]];if(j===s&&B===C)h.add(B);}\n calls+=p;lookupPrefix+=p;lookupFinal=p+lookupFinal;boards++;\n if(ever)early++;if(ever&&g)absorbed++; ever||=g;\n }\n}\nfor(const x of Object.values(hist)){if(x.size>1)aliases++;if(x.size===1)canonicalChecked++}\nreturn {boards,early,absorbed,failed,canonicalChecked,aliases};\n")());
```

The endpoint lemma reorganizes the existing compiler; it does not claim an additional numerical gain or solve Collatz.
