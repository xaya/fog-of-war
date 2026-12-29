// Deterministic blinded membership testing and sealed-envelope silent reads over
// Curve25519 with x-only Elligator 2.
// Code by Xaya Developers; see LICENSE and the paper for scope and attribution.
//
// Two standalone protocol layers live here:
//   1. The original two-flight blinded membership reference (petBuild / petRespond /
//      petFinish / petFinishInv / petFlightHash / petMerklePath / petMerkleVerify),
//      pinned to the historical 2026-08-01 Dungeon Channel fixture (1ad3b7f).
//   2. The sealed-envelope silent-read primitives (wire v7/v8 form) and wire
//      acceptance gate (pointAcceptable / dummyPointBase / silSeedFromMaster /
//      silScalar / silBuildSet / silVictimPoint / silBoxPad / silBoxBank /
//      silObserverPad / silOpenBank), pinned to a Dungeon Channel wire-v8
//      rules.wasm fixture.
//
// Scalar masking (`mask252`): clears the top four bits of byte 31 of a 32-byte
// little-endian SHA-256 digest and replaces an all-zero output with 1, producing
// a nonzero scalar in [1, 2^252 - 1] < ell (the prime subgroup order).
//
// Domain-separation hygiene: both the historical two-flight pad (Elligator 2) and
// `dummyPointBase` (fixed-base s_i * G) hash "DCHD" || seed || LE32(round) ||
// LE16(index). Never reuse the same seed across both protocol layers.
//
// Neither layer authenticates channel traffic, enforces seed lifecycles, or proves
// privacy against active deviations on its own. Duplicate points remain visible in
// transcripts; sorting and table comparisons are data-dependent (not constant-time);
// Merkle helpers share static scratch storage and must be serialized by callers.
// Unless explicitly noted otherwise, callers must provide readable/writable buffers
// of the exact documented byte sizes; the v7/v8 silent-read helpers stage inputs
// before writing outputs so overlapping input/output buffers are tolerated safely.
#pragma once

#include <cstdint>

namespace fow {

constexpr int HASH_BYTES = 32;

// ---------------------------------------------------------------------------
// Raw group operations (Montgomery u-coordinates, 32-byte little-endian, canonical)
// ---------------------------------------------------------------------------

// out = scalar * point, RFC 7748 ladder over 255 bits of `scalar` AS GIVEN, with no
// X25519 clamping: the specified scalar values and their mod-ell inverses must be
// applied unchanged so scalar compositions (a*(b*P) == b*(a*P), a^-1*(a*P) == P)
// and deterministic transcript audits agree. Points this library derives itself are
// cofactor-cleared; peer-supplied points are not validated here. Returns false only
// on a null argument.
bool scalarMult(const uint8_t scalar[32], const uint8_t point[32], uint8_t out[32]);

// Elligator 2 (Z = 2, x-only) of SHA-256 over `msg`, cofactor cleared by *8.
// Deterministic encoding intended to have unknown discrete logarithms. This is
// not the RFC 9380 uniform hash-to-curve suite; see the paper's assumptions.
void hashToPoint(const uint8_t* msg, uint32_t len, uint8_t out[32]);

// Wire point acceptance gate (used by Dungeon Channel at decode of Q, T and N):
// returns true iff `x` is a canonical little-endian integer < p = 2^255 - 19 and
// not one of the five canonical x-coordinates whose point order divides 8 on
// Curve25519 or its quadratic twist. Large-order twist points pass; see the paper
// for why an Euler check is avoided on a metered referee path.
bool pointAcceptable(const uint8_t x[32]);

// Modular multiplicative inverse in the prime subgroup scalar field:
// out = scalar^(ell - 2) mod ell, for 0 < scalar < ell (little-endian).
// Returns false on null arguments, zero, or scalar >= ell.
bool scalarInvModL(const uint8_t scalar[32], uint8_t out[32]);

// Fixed-base pad dummy (Dungeon Channel wire v7/v8 form): s_index * G (basepoint
// u = 9), with s_index = mask252(SHA256("DCHD" || seed || LE32(round) || LE16(index))).
// No round scalar multiplies this point afterwards, so keeping `round` in the
// preimage is mandatory even without scalar disclosure: omitting it would repeat
// identical pad bytes across rounds, so two flights would share PAD - max(n_r, n_{r'})
// entries and expose max(n_r, n_{r'}) directly. Returns false only on a null argument.
bool dummyPointBase(const uint8_t seed[HASH_BYTES], uint16_t round, uint16_t index,
                    uint8_t out[32]);

// ---------------------------------------------------------------------------
// The two-flight blinded membership reference
// ---------------------------------------------------------------------------

// Sets are padded to this fixed size with dummies derived from (seed, round), so
// message length is independent of set size. Equality patterns remain visible;
// this does not establish constant-time execution.
constexpr int PET_PAD = 128;
constexpr int PET_POINT_BYTES = 32;
// One direction's first flight: the sorted blinded set S, then the blinded own
// element Q.
constexpr int PET_BUILD_BYTES = (PET_PAD + 1) * PET_POINT_BYTES;

// The round's blinding scalar: mask252(SHA256("DCHP" || seed || LE32(round))).
// Recomputable later from a revealed seed. The paper distinguishes this
// derivation from a proof of cross-round privacy.
void petScalar(const uint8_t seed[HASH_BYTES], uint16_t round, uint8_t out[32]);

// The curve point for an element code: H2C("DCHT" || LE16(code)). Public, cacheable.
void elementPoint(uint16_t code, uint8_t out[32]);

// FLIGHT 1: S = sort_by_bytes{ alpha_r * P_e : e in `elements`, padded to PET_PAD
// with blinded Elligator-2 dummies D_{r,j} } -- all PET_PAD entries sorted TOGETHER,
// so wire order never shows where real elements end and the pad begins -- followed
// by Q = alpha_r * P_own. Writes PET_BUILD_BYTES (4,128 bytes) to `out`.
//
// Duplicates are permitted but visible as repeated points.
// Returns PET_BUILD_BYTES, or -1 on invalid arguments or a set larger than PET_PAD.
int petBuild(const uint8_t seed[HASH_BYTES], uint16_t round, uint16_t ownElement,
             const uint16_t* elements, int count, uint8_t* out);

// FLIGHT 2: out = alpha_r * theirQ. Returns 0 or -1. Answer exactly one Q per
// seed, round and peer: this is a pure function and enforces no limit, and every
// extra answer is one more chosen-point read of this party's set.
int petRespond(const uint8_t seed[HASH_BYTES], uint16_t round,
               const uint8_t theirQ[32], uint8_t out[32]);

// THE BIT (raw, ungated): is theirR present in { alpha_me * s : s in theirS }?
// theirS is their flight-1 set (PET_PAD * 32 bytes), theirR their flight-2 response
// to MY Q. Returns 1 (their set contains my element), 0 (it does not), -1 (bad args).
//
// Symmetry of the underlying relation guarantees both parties get the same answer;
// asymmetric relations give two directed results (which may still coincide on
// individual inputs).
int petFinish(const uint8_t seed[HASH_BYTES], uint16_t round,
              const uint8_t* theirS, const uint8_t theirR[32]);

// Single-ladder finishing: mirrors Dungeon Channel `petNoiseHit`'s single-ladder
// unblinding via cand = (alpha_me^-1 mod ell) * theirR, scanning all PET_PAD entries
// of `theirS` for byte equality with `cand` without early exit.
//
// Validation boundary: unlike `petNoiseHit` (which checks canonicality only on
// `theirR` because MV_FLIGHT already gated N), `petFinishInv` applies full
// `pointAcceptable` to `theirR` (returning 0 on non-canonical or small-order
// `theirR`), and does not pre-validate `theirS` beyond comparing each entry to the
// canonical `cand`. Agrees with `petFinish` on all honest prime-order inputs;
// outside the prime-order subgroup (canonical twist or mixed-order points),
// alpha * alpha^-1 == 1 holds only mod ell, so `petFinish` and `petFinishInv` can
// disagree in either direction (neither result is meaningful there).
// Returns 1, 0, or -1 on null arguments.
int petFinishInv(const uint8_t seed[HASH_BYTES], uint16_t round,
                 const uint8_t* theirS, const uint8_t theirR[32]);

// ---------------------------------------------------------------------------
// Binding a party to the two-flight bytes it sent (historical S, Q, R layout)
// ---------------------------------------------------------------------------
//
// LEAF LAYOUT (depth 8, 256 leaves; distinct from Dungeon Channel's T, Q, N tree):
//   0 .. PET_PAD-1   the blinded set S, in its canonical sorted order
//   PET_PAD          Q, the sender's own blinded element
//   PET_PAD+1        R, the flight-2 response
//   the rest         zero padding, up to PET_MERKLE_LEAVES
//
// Leaves and interior nodes are domain-separated by a 0x00 / 0x01 prefix byte, and
// the LE16 leaf index is inside the leaf preimage.
constexpr int PET_MERKLE_DEPTH = 8;                       // 2^8 = 256 >= 130 leaves
constexpr int PET_MERKLE_LEAVES = 1 << PET_MERKLE_DEPTH;
constexpr int PET_MERKLE_PATH_BYTES = PET_MERKLE_DEPTH * HASH_BYTES;
constexpr int PET_LEAF_Q = PET_PAD;                       // index of Q
constexpr int PET_LEAF_R = PET_PAD + 1;                   // index of R
constexpr int PET_LEAVES_USED = PET_PAD + 2;

// The root. flight1 is PET_BUILD_BYTES (S then Q); flight2 is the 32-byte response.
// Returns 0, or -1 on a null argument (out untouched).
int petFlightHash(const uint8_t* flight1, const uint8_t flight2[32],
                  uint8_t out[HASH_BYTES]);

// The sibling path for one leaf, bottom level first: PET_MERKLE_PATH_BYTES (256) bytes.
// Returns 0, or -1 on a bad index or a null argument.
int petMerklePath(const uint8_t* flight1, const uint8_t flight2[32], int leafIndex,
                  uint8_t* outPath);

// Recompute the root from one leaf and its path, and compare against `root`. Runs
// 9 SHA-256 evaluations (1 leaf hash + PET_MERKLE_DEPTH = 8 interior hashes).
// Returns 1 if `leaf` sits at `leafIndex` of `root`, 0 if not, -1 on a bad arg.
int petMerkleVerify(int leafIndex, const uint8_t leaf[32], const uint8_t* path,
                    const uint8_t root[HASH_BYTES]);

// ---------------------------------------------------------------------------
// Sealed-envelope silent sight read (Dungeon Channel wire v7/v8 form)
// ---------------------------------------------------------------------------
//
// Replaces the two-flight sight response R = alpha * Q with one-way silent opening
// (present in Dungeon Channel by wire v3; consolidated to merged 32-point T,
// folded Q, separated DCHY silSeed, and fixed-base dummies in v7; compacted per
// seat in v8):
//   * Observer i publishes a single merged sight-and-lock set T_{i,r} of SIL_PAD
//     sorted points under delta_{i,r} = silScalar(silSeed_i, r, 'H'), padded with
//     fixed-base dummies dummyPointBase(silSeed_i, r, k).
//   * Victim j commits Q_{j,r} = rho_{j,r} * P_own under rho_{j,r} =
//     silScalar(silSeed_j, r, 'G'), and encrypts its SIL_BOX_BYTES commitment
//     opening once per entry of T_{i,r}:
//       X_k    = rho_{j,r} * T_{i,r}[k]
//       box[k] = opening XOR SHA256("DCHK" || X_k || u8(j) || u8(i) || LE16(r))[0..19)
//   * Observer i runs ONE ladder X* = delta_{i,r} * Q_{j,r}, derives pad K*, and
//     trial-XORs K* against all SIL_PAD boxes, accepting a plaintext only when it
//     satisfies the victim's standing hash commitment (an authenticated opening
//     predicate under the surrounding channel's binding assumptions).
//
// Note on round width: `silScalar` accepts a 32-bit round (matching Dungeon Channel's
// LE32(roundAbs) scalar preimage), whereas the builders and `silBoxPad` accept a
// 16-bit round (matching Dungeon Channel's 16-bit wire round; `silBoxPad` encodes
// LE16(round)). Never wrap the 16-bit round under one seed.
//
// Note on validation vs Dungeon Channel: Dungeon Channel's low-level `silBoxBank`
// relies on MV_FLIGHT decoding having already gated every T entry with
// `pointAcceptable`. Here `silBoxBank` validates all SIL_PAD entries of `observerT`
// directly (and `silObserverPad` validates `victimQ`), so bytes match Dungeon Channel
// on all valid protocol inputs while protecting standalone callers.
constexpr int SIL_PAD = 32;
constexpr int SIL_SET_BYTES = SIL_PAD * PET_POINT_BYTES;       // 1,024 bytes
constexpr int SIL_BOX_BYTES = 19;                              // opening tail width
constexpr int SIL_BANK_BYTES = SIL_PAD * SIL_BOX_BYTES;        // 608 bytes / peer

// silSeed = SHA256("DCHY" || master0). Reads 32 bytes, writes 32 bytes.
// Returns false only on null arguments.
bool silSeedFromMaster(const uint8_t master0[HASH_BYTES], uint8_t out[HASH_BYTES]);

// Per-round silent-read scalar: mask252(SHA256("DCH" || role || silSeed || LE32(round))).
// `role` must be 'G' (victim rho) or 'H' (observer delta); any other role returns false.
// Reads 32 bytes, writes 32 bytes.
bool silScalar(const uint8_t silSeed[HASH_BYTES], uint32_t round, char role,
               uint8_t out[32]);

// Observer's merged sight-and-lock set T: SIL_PAD sorted points (delta * P_e for
// elements[0..count-1], padded with dummyPointBase(silSeed, round, k) for k >= count).
// Reads `silSeed` (32 B) and `elements` (count entries, may be null iff count == 0);
// writes SIL_SET_BYTES (1,024 B) to `outT` (staged, so aliasing `silSeed` is safe).
// Returns SIL_SET_BYTES, or -1 on invalid arguments or count > SIL_PAD.
int silBuildSet(const uint8_t silSeed[HASH_BYTES], uint16_t round,
                const uint16_t* elements, int count, uint8_t* outT);

// Victim's committed blinded element Q = rho * P(ownElement). Reads 32 B, writes 32 B.
// Returns false only on null arguments.
bool silVictimPoint(const uint8_t silSeed[HASH_BYTES], uint16_t round,
                    uint16_t ownElement, uint8_t outQ[32]);

// 19-byte box pad: SHA256("DCHK" || sharedX || u8(victim) || u8(observer) || LE16(round))[0..19).
// Reads 32 B, writes SIL_BOX_BYTES (19 B). Returns false on null arguments.
bool silBoxPad(const uint8_t sharedX[32], uint8_t victim, uint8_t observer,
               uint16_t round, uint8_t out[SIL_BOX_BYTES]);

// Victim builds its SIL_BANK_BYTES (608-byte) encrypted opening bank for `observer`
// from `observerT` (SIL_SET_BYTES = 1,024 B) and `opening` (SIL_BOX_BYTES = 19 B).
// Stages inputs before writing `outBank`, so aliasing `silSeed`/`opening`/`observerT`
// is safe. Refuses any entry of `observerT` that fails `pointAcceptable` (-1).
// Returns SIL_BANK_BYTES or -1 on invalid arguments.
int silBoxBank(const uint8_t silSeed[HASH_BYTES], uint16_t round,
               const uint8_t* observerT, uint8_t victim, uint8_t observer,
               const uint8_t opening[SIL_BOX_BYTES], uint8_t* outBank);

// Observer derives its single 19-byte opening pad K* = silBoxPad(delta * victimQ, ...).
// Reads `silSeed` (32 B) and `victimQ` (32 B); writes SIL_BOX_BYTES (19 B).
// Refuses any `victimQ` that fails `pointAcceptable`. Returns false on invalid args.
bool silObserverPad(const uint8_t silSeed[HASH_BYTES], uint16_t round,
                    const uint8_t victimQ[32], uint8_t victim, uint8_t observer,
                    uint8_t outPad[SIL_BOX_BYTES]);

// Observer trial-XORs `pad` (19 B) against all SIL_PAD boxes in `bank` (608 B) without
// early exit and calls `matches(candidate, ctx)` for every slot (32 invocations).
// Writes the first matching plaintext to `outOpening` (19 B) and returns 1, or returns 0
// with `outOpening` untouched if no box matched. `ctx` may be null if `matches` accepts
// null; returns -1 if `pad`, `bank`, `matches`, or `outOpening` is null.
int silOpenBank(const uint8_t pad[SIL_BOX_BYTES], const uint8_t* bank,
                bool (*matches)(const uint8_t candidate[SIL_BOX_BYTES], void* ctx),
                void* ctx, uint8_t outOpening[SIL_BOX_BYTES]);

} // namespace fow
