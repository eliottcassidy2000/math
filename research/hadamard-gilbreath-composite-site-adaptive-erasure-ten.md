# Ten attempted sites with one erased composite residue report

Use [Weil's sharp composite-site results](https://github.com/eliottcassidy2000/abstract-structures/blob/1804cc3d695af49c0130588bf2fe93cdf598a3f3/abstract-concepts/gilbreath-eighteen-composite-sites-one-erasure.md) for the same finite T6 planted-transcript certificate. The two overlapping panels constitute one block and the other eight ambiguous panels occupy mutually disjoint blocks, with no admissible read serving two different blocks. Unanchored tests are unchanged. One flagged failure erases a whole site, not one prime coordinate, and sites cannot be reread.

**The exact adaptive budget is 10 attempted sites, versus 18 fixed. The smallest possible largest modulus at budget 10 stays 244001.**

For the upper bound, try one of the single-site certificates in each block. On an erasure, switch only the affected block to the other named site. The eight isolated blocks and the overlap have two distinct valid sites each (the explicit bank linked above). For the overlap use 435679 mod 24769 and, as alternate, 435733 mod 244001. The second attempt in that block cannot be erased. So at most nine primary attempts and one alternate are made.

For the lower bound, follow replies agreeing with the actual transcript. At least one successful site is needed in each of the nine blocks, because without any successful site its wrong tape remains unanchored. Erase the first attempted site to obtain at least ten attempts.

To bound the modulus at budget ten, let the all-correct path first query a site in the overlap. An adversary now erases that site and returns actual values thereafter. The remaining nine attempts must place one successful report into every block, so the backup in the overlap must be a single-site certificate. Moreover the primary site must itself be capable of a single-site certificate with some chosen modulus: if the first overlap report by itself does not certify, then a second overlap report is required on the truthful path. Erase that second report instead. No extra site is available there, since eight non-overlap successes and three overlap attempts would take eleven. Thus the first site's chosen modulus suffices on its own on the truthful path, and a distinct backup site suffices on its own when it is erased. The sharp second-site threshold proved in the linked fixed-bank replay applies. Adaptivity changes how often redundancy is purchased, not the precision needed at a backup.

This is a finite certificate for the given 100 panels, not a claim about all prime windows.
