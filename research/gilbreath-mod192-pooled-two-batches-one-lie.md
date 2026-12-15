# Two simultaneous pairs per batch suffice for the five-band guard with one lie

On [the mod-192 paired-check fixture](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md), pass bands 0,2,4 and reject bands 1,3. A binary pooled query can ask membership in any interval of bands; the two named boundary bits are XORed. Repeat reports allowed.

In batch one ask memberships in [1,2] and [2,3]. Their truthful codes for bands 0 through 4 are 00,10,11,01,00. In batch two ask the query below twice. If the two answers agree, apply the unanimous decision; if they disagree, the first batch must have been truthful, so accept for code 00 or 11 only.

| First batch | Second-batch interval | Unanimous yes | Unanimous no |
|---|---|---|---|
| 00 | [1,3] | reject | pass |
| 10 | [1,1] | reject | pass |
| 01 | [3,3] | reject | pass |
| 11 | [2,2] | pass | reject |

Proof: after 00 the only opposite-status candidates are bands 1 and 3 with no lie remaining, while pass survivors 0 and 4 have one lie remaining. The query separates the two groups and the latter cannot fake a unanimous yes. After 10, only 1 has reject status among the survivors and the other candidates have already spent their lie. After 01 the symmetric argument applies. After 11, only 2 has pass status among survivors and the other candidates have already spent their lie. The two reports need not be scheduled sequentially inside either batch. Three reports cannot work even with unrestricted feedback: the first interval cannot separate the two statuses, so two opposite bands can both give the first answer honestly, and two remaining responses cannot distinguish them under one lie. A fixed bank requires six reports by the paired fixture theorem. Thus the exact one-lie cost sequence by feedback rounds is six fixed and four with two rounds or fully adaptive. This charges pooled bits and does not claim all good bands withstand corrupted physical labels without access to the requisite distinct endpoint copies.