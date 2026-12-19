# The existing 66-sample cut already excludes the 16/93 equality cycle

The [16/93 equality cycle](https://github.com/eliottcassidy2000/math/blob/1f3dc3ac5659c35981d231ca10000b6ce4a3ef51/research/hadamard-rule30-width29-sixteen-over-ninety-three.md) contains the earlier [66-sample forbidden factor](https://github.com/eliottcassidy2000/math/blob/658783bb1eb602ceccf37384b49d6fb64bfba015/research/euler-rule30-width29-66-sample-relative-cut.md) after 38 complete gaps. Those gaps consume 118 zero-phase sample intervals. Thus an old 66-sample impossibility predicts failure by sample 184, exactly the failure found by the [new scan](https://github.com/eliottcassidy2000/math/blob/c7d405b87869ca698943fb645b4c5ceec49ca2cc/research/gauss-rule30-width29-cut-sixteen-over-ninety-three-equality.md). The old shorter factor can replace the newly scanned longer one as a sound exclusion, although using a shorter, stronger filter could change the subsequent graph's vertex numbers or optimum.

```js
const w="411341113414111341113414111341113414111341113414111341134113424414111341113414134111342441413";
const f="1341113414111341134113";
const j=w.indexOf(f);
const elapsed=[...w.slice(0,j)].reduce((s,g)=>s+1+ +g,0);
if(j!==38||elapsed!==118||elapsed+66!==184)throw Error("reused exclusion");
```

Pattern-test the current bank before launching a new width lift: finding a known factor anywhere in a proposed cyclic word, including across its join, already excludes the candidate. This does not improve the latest overall rate bound by itself. It is an exact match of named factors, not a resemblance between their densities.
