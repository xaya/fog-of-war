# Fog of war without zero-knowledge proofs

A deterministic C++17 reference for blinded membership testing and
sealed-envelope silent reads over Curve25519, with a
[paper](paper/blinded-sighting-test.pdf) and an independent BigInt
implementation. Code by **Xaya Developers**, under the [MIT licence](LICENSE).
The paper lists its research authors separately.

This repository provides two self-contained protocol layers:

1. **Two-flight blinded membership (`petBuild`, `petRespond`, `petFinish`,
   `petFinishInv`, Merkle helpers).** Each party holds an element and a set.
   After exchanging two flights, A computes whether A's element is in B's set
   and B computes the reverse membership. Symmetry of the underlying relation
   guarantees that both parties get the same answer; asymmetric relations give
   directed results.
2. **Sealed-envelope silent sight read (`pointAcceptable`, `dummyPointBase`,
   `silSeedFromMaster`, `silScalar`, `silBuildSet`, `silVictimPoint`,
   `silBoxPad`, `silBoxBank`, `silObserverPad`, `silOpenBank`).** The wire-v7/v8
   form of Dungeon Channel's silent sight exchange (present by wire v3,
   consolidated in v7, compacted per seat in v8): an observer publishes a single
   merged 32-point sight-and-lock set `T`, each peer publishes its blinded
   element `Q` and a same-size 608-byte encrypted bank of its 19-byte commitment
   opening, and an observer whose beam covers the peer decrypts the opening in
   one ladder without sending any reply or notifying the target.

Honest correctness for both layers is conditional on the group, encoding, and
collision assumptions stated in the paper. Neither layer establishes privacy
against malicious inputs on its own or implements a complete game channel.

## Scope

The two-flight API preserves the original sight-only instrument extracted from
Dungeon Channel, with its frozen test vector from revision `1ad3b7f`
(2026-08-01 14:54 UTC, before the facing beam; outside the private repo's
retained history). It also includes `petFinishInv`, which mirrors the
single-ladder $\alpha^{-1} \bmod \ell$ unblinding pattern used by Dungeon
Channel's `petNoiseHit` (while adding a full `pointAcceptable` gate on `theirR`;
see *Security boundaries*).

The sealed-envelope API and `pointAcceptable` gate match the sight primitives of
[Dungeon Channel](https://github.com/xaya/arcade-dungeonchannel)'s pinned
wire-version-8 implementation (private repository, revision `881f7e4c`;
`blob/rules.wasm` SHA-256 `79e88e71...`) byte-for-byte on valid
protocol inputs, pinned by an end-to-end wire-v8 fixture verified in both C++
and BigInt. In that wire-v8 implementation, those primitives sit beside a
113-point hearing ball `N` (`EARSHOT_BALL = 7`), a depth-8 Merkle flight tree,
compact per-seat envelopes and beep responses (`5,383 / 6,023 / 6,663` bytes per
ordinary player-round at 2 / 3 / 4 seats), `pointAcceptable` validation on `Q`,
`T` and `N`, and a five-arm settlement court (arms 2--6). This library does not
implement the game's map, signatures, hearing block, `T,Q,N` Merkle tree, epoch
lifecycle, or referee.

The underlying DH matching technique is established prior art. The paper
presents an implementation and game-channel integration case study, with
explicit limits. It does not claim the first cryptographic fog of war, a new
PSI primitive, or a complete malicious-security proof. Its closest comparisons
include [OpenConflict](https://crypto.stanford.edu/~dabo/pubs/papers/onlinegames.pdf),
[Thomson's game proposal](https://edward-thomson.medium.com/preventing-cheaters-in-fog-of-war-games-69f202fbe107),
[financially backed covert security](https://eprint.iacr.org/2021/1652) and,
on the zero-knowledge road, [Dark Forest](https://blog.zkga.me/announcing-darkforest).

## Use

### Two-flight blinded membership

```cpp
#include "fow.hpp"

uint8_t flight[fow::PET_BUILD_BYTES];
fow::petBuild(seed, round, myElement, mySet, count, flight);

uint8_t response[32];
fow::petRespond(seed, round, theirQ, response);
int inTheirSet = fow::petFinishInv(seed, round, theirSet, theirResponse);
```

### Sealed-envelope silent sight read (wire v7/v8 form)

```cpp
#include "fow.hpp"

uint8_t obsSil[32], vicSil[32];
fow::silSeedFromMaster(obsMaster0, obsSil);
fow::silSeedFromMaster(vicMaster0, vicSil);

// Observer publishes merged 32-point sight-and-lock set T (1,024 bytes).
uint8_t obsT[fow::SIL_SET_BYTES];
fow::silBuildSet(obsSil, round, obsElements, obsCount, obsT);

// Victim commits Q (32 bytes) and boxes its 19-byte commitment opening (608 bytes).
uint8_t vicQ[32], bank[fow::SIL_BANK_BYTES];
fow::silVictimPoint(vicSil, round, vicElement, vicQ);
fow::silBoxBank(vicSil, round, obsT, victimSeat, observerSeat, opening, bank);

// Observer derives one 19-byte pad (1 ladder) and scans all 32 boxes silently.
uint8_t pad[fow::SIL_BOX_BYTES], recovered[fow::SIL_BOX_BYTES];
fow::silObserverPad(obsSil, round, vicQ, victimSeat, observerSeat, pad);
int seen = fow::silOpenBank(pad, bank, checkVictimCommitment, &ctx, recovered);
```

Check every return value and provide buffers of the sizes documented in
[the header](include/fow.hpp). Two-flight sets hold at most 128 16-bit codes
(`4,128`-byte flight 1 + `32`-byte response; `8,320` payload bytes both ways;
`290`-byte indexed Merkle leaf opening over the historical `S, Q, R` layout).
Sealed-envelope sight sets hold at most 32 16-bit codes (`1,024`-byte `T`,
`32`-byte `Q`, `608`-byte bank per observer, no reply). Seed each party and
match independently with secure randomness, never share one seed across both
protocol layers (both pad derivations share the `"DCHD"` tag), and never wrap
the 16-bit round counter or continue using a seed after disclosure.

## Security boundaries

- Deterministic derivation makes transcripts recomputable. A surrounding
  protocol must authenticate the actual delivered bytes, bind game inputs,
  manage seed disclosures, and provide sound dispute and timeout rules.
- Revealing a seed exposes its scope retrospectively. In the two-flight
  exchange, a single disclosed round scalar exposes that round's set, query,
  and real count; in sealed-envelope sight, victim (`rho`) and observer
  (`delta`) use separate scalars derived from `silSeed` (`"DCHY" || master_0`),
  which Dungeon Channel separates from per-epoch `(pathSeed, petSeed)` so
  mid-match epoch reveals never unblind `Q` or `T`. Later penalties cannot undo
  a leak.
- For two-flight membership, answer exactly one query per seed, round, and
  peer: `petRespond` is pure and enforces no limit, and each malicious query
  acts as a chosen-predicate oracle over the responder's set. Sealed-envelope
  sight removes the sight response entirely (leaving no target feedback and no
  sight chosen-$Q$ oracle); Dungeon Channel retains one per-round response only
  for its directionless 7-step hearing ball.
- Point validation differs by helper: raw `petFinish` has no point gate (a
  set containing canonical or non-canonical zero paired with an all-zero
  response forces 1); `petFinishInv` applies
  full `pointAcceptable` to `theirR` only and compares each `theirS` entry
  against the canonical unblinded candidate (outside the prime-order subgroup,
  `petFinish` and `petFinishInv` can disagree in either direction);
  `silBoxBank` validates every entry of `observerT` with `pointAcceptable` and
  `silObserverPad` validates `victimQ` (whereas Dungeon Channel gates `Q`, `T`
  and `N` at `MV_COMMIT`/`MV_FLIGHT` decode, and its `petNoiseHit` checks
  canonicality on `theirR`). `pointAcceptable` rejects non-canonical encodings
  and the five order-dividing-8 x-coordinates on Curve25519 and its twist, while
  admitting large-order twist points.
- Fixed-base pad dummies (`dummyPointBase`, $s_k \cdot G$) have no outer round
  scalar, so the round counter in `"DCHD"` is mandatory even when no scalar is
  ever disclosed; omitting it would repeat identical pads across rounds so two
  flights share `PAD - max(n_r, n_{r'})` entries, directly exposing
  `max(n_r, n_{r'})`.
- Padding fixes message length, not every equality pattern. Duplicate entries
  remain visible in sets, and in two-flight transcripts two parties' responses
  coincide exactly when their elements coincide.
- The code is not constant-time (sorting and comparisons are data-dependent),
  and the Merkle helpers share static scratch storage and must be serialized.

Do not replace hash-to-point with `H(element) * G`: when discrete logarithms
are public, one response lets a requester enumerate the peer's entire set. The
independent tests demonstrate this failure.

## Build and verify

Requires a C++17 compiler supporting `unsigned __int128`; the independent check
also requires Node.js.

```sh
make test      # RFC 7748, all 65,536 element points, pointAcceptable, inverse finish, 1ad3b7f & wire-v8 fixtures, Merkle openings
make verify    # independent BigInt verification of both fixtures, pointAcceptable, inverse finish, and the known-log break
make paper     # regenerate the PDF with Tectonic
```

Passing these checks supports the tested arithmetic, encodings, and pinned
vectors. It does not prove privacy, novelty, or absence of implementation
defects. The paper separates exact standalone byte/operation counts from pinned
Dungeon Channel wire-v8 measurements (Wasmtime 46.0.1 fuel and Arcade platform
limits).
