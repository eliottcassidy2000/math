# All three optimal row-174 panels work online
The third final-prefix panel in [the four-panel classification](./gauss-row174-complete-four-panel-final-prefix-classification.md), Q={3,5,11,13,61,809,2003,5897}, also certifies every arrived prefix of the 8,388,608-gap seed at row 174 without lookahead. There is no endpoint or interval-sum read. The pair (2003,17) fails even at the final prefix, so exactly three panels are jointly optimal online in cardinality eight and ceiling 5897.

Run [the original exact online compiler](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md#executable-compiler) dynamically starting at the base certificate depth, rather than initializing at depth 174:

```js
const Q=[3,5,11,13,61,809,2003,5897];
const a=onlineTail(Q,1024,1,0);
if(a.final!==34||a.steps!==35306||a.positions.join()!=="8171")throw Error("base");
const r=onlineTail(Q,8388608,1024,a.final);
if(r.final!==174||r.provisional!==174||r.positions.join()!=="148948157"||
   r.steps!==2685015243||r.closures!==5236741||r.peak!==412)
 throw Error(JSON.stringify(r));
```

At prefix lengths 1 through 8 million in increments of 1,048,576, the running worst depths were
158, 164, 164, 164, 166, 174, 174, 174. The peak of 412 is a count of simultaneously live diagonal histories, not distinct positions. A row already known to be binary propagates by XOR, so an online depth at most 174 determines row 174 upon arrival. Independent fixed final-prefix tests are not used to prune online histories.
