# The raw width-25 failure has a local phase clock

The [common raw 127-sample forbidden block](https://github.com/eliottcassidy2000/math/blob/dbb059f11b3ecebcae9b3c59bb630cadec1254fe/research/rule30-width25-common-raw-extremizer-cut.md) excludes the single rotation class that realizes both sharp width-24 rates. Starting from **all** width-25 states, shift the sample start from phase 16 to any phase k in **15–20**, using the published zero-based gap-share origin. Then the exact first failure length is **143−k**.

| Start phase | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---:|---:|---:|---:|---:|---:|
| Raw failure length | 128 | 127 | 126 | 125 | 124 | 123 |

In every case the last four exact counts are **854,1060,1299,0**. Thus dropping four samples from the original forbidden word leaves another forbidden word, now of length 123. Its 122-sample prefix is feasible, so the reduced factor is sharp at that start. This is a raw finite obstruction and does not assume any stabilized width-24 bank. The corresponding [projected clocks](https://github.com/eliottcassidy2000/math/blob/25d9c8b3bc6e2c09d02120cde6a30dd5e2f82378/research/rule30-width25-all-phase-witness-countdown.md) fail precisely 83 samples sooner for these phases.

### Replay

Use `full25` from the linked raw test. The following uses fresh unrestricted start states for each phase.

~~~js
const w="13411134141341134111341411";
for(let k=15;k<=20;k++){
 const a=full25(w,k,140);
 if(a.length!==143-k||a.slice(-4).join()!=="854,1060,1299,0")
  throw Error(JSON.stringify({k,len:a.length,tail:a.slice(-4)}));
}
~~~

The matching counts do not prove equality of the underlying intermediate state sets. No global shortest forbidden factor or new width-25 rate is asserted here.