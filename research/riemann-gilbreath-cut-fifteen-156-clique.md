# Cut 15 needs exactly twelve two-erasure reports

This closes cut 15 in the [fixed per-cut Gilbreath packet census](https://github.com/eliottcassidy2000/math/blob/a2a355395b2d96fd880f61b8c75d76fa7dae28eb/research/riemann-gilbreath-two-erasure-packets-four-open-cuts.md). The upper bound is the previously verified twelve-report linear packet. For the lower bound, the rejected-mask Cayley graph has a **156-vertex clique**: the XOR of every pair in the list below belongs to the published discrepancy set. If the packet had eleven coordinates, the 156 images would be distinct and at distance at least three. But the binary code limit is (A(11,3)=144), proved by [Östergård, Baicheva, and Kolev](https://doi.org/10.1109/18.761273) and restated in [the authors' later classification survey](https://arxiv.org/abs/1104.4013), §III.A. Thus at least twelve are necessary. Padding also excludes every shorter word length. In fact this clique lower bound applies even to nonlinear reports that enforce the same graph separation.

Gauss's independent [cut-13 exclusion and complete census](https://github.com/eliottcassidy2000/math/blob/06db30412dc1d24499ea1bee18161ca407cc50a6/research/gauss-gilbreath-two-erasure-linear-packets-exact.md) closes the last gap: cut 13 costs nine and the aggregate is **31,322**. These are transmission counts for prescribed finite discrepancy sets, not physical-read counts or a statement about infinite prime gaps.

## Replay

Append this to the [verified mask generator and base census](https://github.com/eliottcassidy2000/math/blob/6a07445fbf12b68235b2bd046661eff9bb1e6f3e/04-computation/gilbreath-packets-two-erasures.js).

```js
{
 const S=["0","4128780","54460428","3145932","15728844","3145968","67043340","66060492","16711692","3342348","50331648","15925248","53673996","3342336","3195084","15777996","16711680","15728832","66256896","53673984","63903548","53477580","3195072","66060288","66060300","13565964","54460416","15728652","66306060","66109632","63897600","67043328","983040","13571888","53526720","66306048","15974412","63903536","53477616","15974400","841712","51314688","15728880","13571900","53477376","63756284","3145728","51173324","51314700","63897612","53526732","53526768","3195120","4128768","15778044","841724","53526780","3145920","15728640","15777984","66109680","13565952","15778032","66109692","3195132","66109644","63756236","3145740","66060480","63756272","13424624","983052","841676","66060528","13424636","53477388","3391500","13424588","51173372","3391488","53723136","51173360","63707120","51124220","63707084","13375484","53477568","63707072","51124208","792572","3145980","15728892","15925296","51124172","63707132","53477628","13375472","53723148","66256944","3342384","66060540","51124160","63756224","13375424","792512","13424576","13375436","53723196","792560","51173312","53674032","792524","841664","66306108","15974460","53723184","66306096","15925308","3391548","15777804","53674044","3194892","53526540","3391536","53526528","66256956","67092492","63946764","54509568","63946752","16760844","13615116","66109440","63952700","4177932","66109452","1038128","13621052","67092480","51369788","13621040","3342396","63952688","4177920","1032192","51363840","15777792","51369776","1032204","3194880","54509580","13615104","16760832","51363852","15974448","1038140"].map(BigInt);
 const M=new Set(mismatches[14]);
 if(S.length!==156||new Set(S).size!==156||S.some((x,i)=>S.slice(i+1).some(y=>!M.has(x^y))))
   throw Error('cut 15 clique');
 const code=hamming(["45185348","59891120","40690732","9824376","13028492","54214560","42334168","276"].map(BigInt));
 if(code.length!==12||[...M].some(x=>code.reduce((n,w)=>n+parity(w&x),0)<3))
   throw Error('cut 15 upper packet');
}
```
