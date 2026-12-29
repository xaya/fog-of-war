// Tests for the blinded sighting test and sealed-envelope silent read.
//
// RFC 7748 known answers, sampled group properties, point acceptance gate,
// single-ladder inverse finishing, directed membership, Merkle openings,
// the historical 2026-08-01 fixture, and the current Dungeon Channel wire-v8
// sealed-envelope silent-read fixture. The independent BigInt implementation
// checks both fixtures and the stated counterexamples.
#include "fow.hpp"
#include "sha256.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>

namespace {

int g_checks = 0;
int g_failures = 0;

void check(bool cond, const char* what) {
  ++g_checks;
  if (!cond) { ++g_failures; std::printf("  FAIL: %s\n", what); }
}
void pass(const char* what) { std::printf("PASS: %s\n", what); }

bool hexTo(const char* hex, uint8_t* out, int n) {
  for (int i = 0; i < n; ++i) {
    int hi = -1, lo = -1;
    const char a = hex[2 * i], b = hex[2 * i + 1];
    if (a >= '0' && a <= '9') hi = a - '0';
    else if (a >= 'a' && a <= 'f') hi = a - 'a' + 10;
    if (b >= '0' && b <= '9') lo = b - '0';
    else if (b >= 'a' && b <= 'f') lo = b - 'a' + 10;
    if (hi < 0 || lo < 0) return false;
    out[i] = (uint8_t)((hi << 4) | lo);
  }
  return true;
}

void hexOf(const uint8_t* p, int n, char* out) {
  static const char* D = "0123456789abcdef";
  for (int i = 0; i < n; ++i) { out[2 * i] = D[p[i] >> 4]; out[2 * i + 1] = D[p[i] & 15]; }
  out[2 * n] = 0;
}

// RFC 7748's clamping, applied HERE rather than in the ladder: the library must not
// clamp (see fow.hpp), so this is how the unclamped core is still held to the
// world's most-checked X25519 vectors.
void clamp(uint8_t k[32]) {
  k[0] &= 248;
  k[31] &= 127;
  k[31] |= 64;
}

void testRfc7748Vectors() {
  // RFC 7748 section 5.2, vector 1.
  uint8_t k[32], u[32], want[32], got[32];
  check(hexTo("a546e36bf0527c9d3b16154b82465edd62144c0ac1fc5a18506a2244ba449ac4", k, 32) &&
        hexTo("e6db6867583030db3594c1a424b15f7c726624ec26b3353b10a903a6d0ab1c4c", u, 32) &&
        hexTo("c3da55379de9c6908e94ea4df28d084f32eccf03491c71f754b4075577a28552", want, 32),
        "RFC 7748 vector 1 parses");
  clamp(k);
  check(fow::scalarMult(k, u, got), "the ladder runs");
  check(std::memcmp(got, want, 32) == 0, "RFC 7748 VECTOR 1 MATCHES");

  // Vector 2.
  uint8_t k2[32], u2[32], want2[32];
  check(hexTo("4b66e9d4d1b4673c5ad22691957d6af5c11b6421e0ea01d42ca4169e7918ba0d", k2, 32) &&
        hexTo("e5210f12786811d3f4b7959d0538ae2c31dbe7106fc03c3efc4cd549c715a493", u2, 32) &&
        hexTo("95cbde9476e8907d7aade45cb4b873f88b595a68799fa152e6f8f7647aac7957", want2, 32),
        "RFC 7748 vector 2 parses");
  clamp(k2);
  fow::scalarMult(k2, u2, got);
  check(std::memcmp(got, want2, 32) == 0, "RFC 7748 VECTOR 2 MATCHES");

  // The iterated vector: k = u = 9, one round, then 1000 rounds.
  uint8_t kk[32] = {9}, uu[32] = {9}, tmp[32], w1[32], w1000[32];
  check(hexTo("422c8e7a6227d7bca1350b3e2bb7279f7897b87bb6854b783c60e80311ae3079", w1, 32) &&
        hexTo("684cf59ba83309552800ef566f2f4d3c1c3887c49360e3875f2eb94d99532c51", w1000, 32),
        "the iterated vectors parse");
  for (int i = 0; i < 1000; ++i) {
    uint8_t ck[32];
    std::memcpy(ck, kk, 32);
    clamp(ck);
    fow::scalarMult(ck, uu, tmp);
    std::memcpy(uu, kk, 32);
    std::memcpy(kk, tmp, 32);
    if (i == 0) check(std::memcmp(kk, w1, 32) == 0, "RFC 7748 ITERATION 1 MATCHES");
  }
  check(std::memcmp(kk, w1000, 32) == 0, "RFC 7748 ITERATION 1000 MATCHES");
  pass("ladder matches RFC 7748 known answers with test-side clamping");
}

void testHashToCurveLandsInThePrimeOrderSubgroup() {
  // Check sampled nonidentity points. Zero output alone does not distinguish
  // the identity from every low-order input in an x-only ladder, so also check
  // (l-1)P has P's x-coordinate (negation in the prime-order subgroup).
  uint8_t ell[32];
  check(hexTo("edd3f55c1a631258d69cf7a2def9de1400000000000000000000000000000010", ell, 32),
        "the group order parses");
  uint8_t ellMinusOne[32];
  std::memcpy(ellMinusOne, ell, 32);
  --ellMinusOne[0];
  int allZero = 1, allNonzero = 1, allNegate = 1, anyDistinct = 0;
  uint8_t prev[32] = {0};
  for (uint16_t i = 0; i < 64; ++i) {
    uint8_t p[32], q[32];
    fow::elementPoint(i, p);
    uint8_t nonzero = 0;
    for (int j = 0; j < 32; ++j) nonzero |= p[j];
    if (!nonzero) allNonzero = 0;
    fow::scalarMult(ell, p, q);
    for (int j = 0; j < 32; ++j) if (q[j] != 0) allZero = 0;
    fow::scalarMult(ellMinusOne, p, q);
    if (std::memcmp(p, q, 32) != 0) allNegate = 0;
    if (i > 0 && std::memcmp(p, prev, 32) != 0) anyDistinct = 1;
    std::memcpy(prev, p, 32);
  }
  check(allZero, "l * H2C(e) == O FOR EVERY SAMPLED ELEMENT (on-curve, cofactor cleared)");
  check(allNonzero && allNegate, "sampled points are nonzero and (l-1)P has P's x-coordinate");
  check(anyDistinct, "and the sampled points are not all identical");

  // Determinism: the same input always gives the same point.
  uint8_t a[32], b[32];
  fow::elementPoint(611, a);
  fow::elementPoint(611, b);
  check(std::memcmp(a, b, 32) == 0, "hash-to-curve is deterministic");

  // The correctness theorem assumes distinct real elements give distinct
  // x-coordinates and no element gives the identity. The universe is 2^16 codes,
  // so check it exhaustively rather than sample it.
  static uint8_t all[65536][32];
  int zero = 0;
  for (uint32_t code = 0; code < 65536; ++code) {
    fow::elementPoint((uint16_t)code, all[code]);
    uint8_t acc = 0;
    for (int j = 0; j < 32; ++j) acc |= all[code][j];
    if (!acc) ++zero;
  }
  std::qsort(all, 65536, 32,
             [](const void* x, const void* y) { return std::memcmp(x, y, 32); });
  int dup = 0;
  for (int i = 1; i < 65536; ++i)
    if (std::memcmp(all[i - 1], all[i], 32) == 0) ++dup;
  check(zero == 0 && dup == 0,
        "ALL 65,536 ELEMENT POINTS ARE NONZERO AND PAIRWISE DISTINCT");
  int allAcceptable = 1;
  for (int i = 0; i < 65536; ++i)
    if (!fow::pointAcceptable(all[i])) allAcceptable = 0;
  check(allAcceptable == 1, "ALL 65,536 ELEMENT POINTS PASS pointAcceptable");
  pass("hash-to-curve: Elligator 2, in the prime-order subgroup, distinct over the universe");
}

void testPointAcceptanceGateAndInverseFinishing() {
  // All five canonical small-order x-coordinates (order dividing 8 on Curve25519 or twist)
  // must be rejected AND must satisfy 8 * x == 0.
  const char* smallHex[5] = {
      "0000000000000000000000000000000000000000000000000000000000000000",
      "0100000000000000000000000000000000000000000000000000000000000000",
      "e0eb7a7c3b41b8ae1656e3faf19fc46ada098deb9c32b1fd866205165f49b800",
      "5f9c95bca3508c24b1d0b1559c83ef5b04445cc4581c8e86d8224eddd09f1157",
      "ecffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff7f",
  };
  const uint8_t eight[32] = {8};
  const uint8_t zero[32] = {0};
  for (int k = 0; k < 5; ++k) {
    uint8_t pt[32], out[32];
    check(hexTo(smallHex[k], pt, 32), "small-order point parses");
    check(!fow::pointAcceptable(pt), "pointAcceptable rejects small-order point");
    fow::scalarMult(eight, pt, out);
    check(std::memcmp(out, zero, 32) == 0, "8 * small-order point == 0");
  }
  // Non-canonical encodings: p, p + 1, and valid point with bit 255 set.
  uint8_t pLe[32], pPlus1[32], hiBit[32];
  hexTo("edffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff7f", pLe, 32);
  hexTo("eeffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff7f", pPlus1, 32);
  fow::elementPoint(42, hiBit);
  check(fow::pointAcceptable(hiBit), "canonical element point passes pointAcceptable");
  hiBit[31] |= 0x80;
  check(!fow::pointAcceptable(pLe) && !fow::pointAcceptable(pPlus1) &&
            !fow::pointAcceptable(hiBit) && !fow::pointAcceptable(nullptr),
        "pointAcceptable rejects p, p+1, bit-255-set, and null");

  // scalarInvModL: boundary inputs (1, L-1, 0, L, L+1, all-0xFF) and pinned known-answer bytes.
  uint8_t ell[32], ellMinus1[32], ellPlus1[32], allFF[32], one[32] = {1}, inv[32];
  hexTo("edd3f55c1a631258d69cf7a2def9de1400000000000000000000000000000010", ell, 32);
  std::memcpy(ellMinus1, ell, 32); --ellMinus1[0];
  std::memcpy(ellPlus1, ell, 32); ++ellPlus1[0];
  std::memset(allFF, 0xFF, 32);
  check(!fow::scalarInvModL(zero, inv) && !fow::scalarInvModL(ell, inv) &&
            !fow::scalarInvModL(ellPlus1, inv) && !fow::scalarInvModL(allFF, inv) &&
            !fow::scalarInvModL(nullptr, inv) && !fow::scalarInvModL(one, nullptr),
        "scalarInvModL rejects 0, ell, ell+1, all-0xFF, and nulls");
  check(fow::scalarInvModL(one, inv) && std::memcmp(inv, one, 32) == 0,
        "scalarInvModL(1) == 1");
  check(fow::scalarInvModL(ellMinus1, inv) && std::memcmp(inv, ellMinus1, 32) == 0,
        "scalarInvModL(ell - 1) == ell - 1");
  uint8_t seedA[32], seedB[32];
  for (int i = 0; i < 32; ++i) { seedA[i] = (uint8_t)(0x21 + i); seedB[i] = (uint8_t)(0x81 + i); }
  uint8_t alpha[32], wantInv[32], p[32], ap[32], back[32];
  fow::petScalar(seedA, 9, alpha);
  hexTo("6e4b43463295f8d2fd2d4afb2be70d12df6d865a13b6199b87f32ecd44f4ba05", wantInv, 32);
  fow::elementPoint(777, p);
  check(fow::scalarInvModL(alpha, inv) && std::memcmp(inv, wantInv, 32) == 0,
        "scalarInvModL(petScalar(seedA, 9)) matches independent BigInt known answer");
  fow::scalarMult(alpha, p, ap);
  fow::scalarMult(inv, ap, back);
  check(std::memcmp(back, p, 32) == 0, "alpha^-1 * (alpha * P) == P");

  // petFinishInv agrees directly with petFinish on honest hits and misses, rejects forged zero,
  // handles mixed canonical/non-canonical set entries, and can disagree on twist points.
  const uint16_t setHit[] = {100, 200, 300};
  const uint16_t setMiss[] = {200, 300, 400};
  static uint8_t fa[fow::PET_BUILD_BYTES], fb[fow::PET_BUILD_BYTES];
  uint8_t ra[32], rb[32];
  fow::petBuild(seedA, 5, 100, setHit, 3, fa);
  fow::petBuild(seedB, 5, 200, setHit, 3, fb);
  fow::petRespond(seedA, 5, fb + fow::PET_PAD * 32, ra);
  fow::petRespond(seedB, 5, fa + fow::PET_PAD * 32, rb);
  const int hitA = fow::petFinish(seedA, 5, fb, rb);
  const int hitB = fow::petFinish(seedB, 5, fa, ra);
  check(hitA == 1 && fow::petFinishInv(seedA, 5, fb, rb) == hitA &&
            hitB == 1 && fow::petFinishInv(seedB, 5, fa, ra) == hitB,
        "petFinishInv matches petFinish directly on honest mutual hit (1 ladder)");
  // Non-canonical entry alongside honest set entries does not disturb honest hit, whereas a
  // non-canonical encoding of the matching entry itself fails to match canonical cand in petFinishInv.
  {
    uint8_t a5[32], a5Inv[32], cand[32];
    fow::petScalar(seedA, 5, a5);
    fow::scalarInvModL(a5, a5Inv);
    fow::scalarMult(a5Inv, rb, cand);
    int matchIdx = -1;
    for (int k = 0; k < fow::PET_PAD; ++k) {
      if (std::memcmp(fb + k * 32, cand, 32) == 0) { matchIdx = k; break; }
    }
    check(matchIdx >= 0, "located exact matching entry in honest flight fb");
    if (matchIdx >= 0) {
      const int otherIdx = (matchIdx == 0) ? 1 : 0;
      static uint8_t mixed[fow::PET_BUILD_BYTES];
      std::memcpy(mixed, fb, sizeof mixed);
      std::memcpy(mixed + otherIdx * 32, pLe, 32);
      check(fow::petFinishInv(seedA, 5, mixed, rb) == 1,
            "unrelated non-canonical entry in theirS does not disrupt an honest match");
      std::memcpy(mixed, fb, sizeof mixed);
      mixed[matchIdx * 32 + 31] |= 0x80;  // non-canonical high-bit encoding of the matching x-coord
      check(fow::petFinish(seedA, 5, mixed, rb) == 1 &&
                fow::petFinishInv(seedA, 5, mixed, rb) == 0,
            "non-canonical encoding of the matching entry misses in petFinishInv while raw petFinish accepts");
    }
  }
  // Twist disagreement counterexample: canonical twist point x = 2 with S[0] = alpha^-1 * R.
  {
    uint8_t twistR[32] = {2}, a5[32], a5Inv[32], twistS0[32];
    fow::petScalar(seedA, 5, a5);
    fow::scalarInvModL(a5, a5Inv);
    fow::scalarMult(a5Inv, twistR, twistS0);
    static uint8_t twistSet[fow::PET_PAD * 32];
    std::memset(twistSet, 0, sizeof twistSet);
    std::memcpy(twistSet, twistS0, 32);
    check(fow::pointAcceptable(twistR) &&
              fow::petFinishInv(seedA, 5, twistSet, twistR) == 1 &&
              fow::petFinish(seedA, 5, twistSet, twistR) == 0,
          "outside the prime-order subgroup (canonical twist x=2), petFinishInv and petFinish disagree");
  }
  fow::petBuild(seedB, 5, 200, setMiss, 3, fb);
  fow::petRespond(seedB, 5, fa + fow::PET_PAD * 32, rb);
  const int missA = fow::petFinish(seedA, 5, fb, rb);
  check(missA == 0 && fow::petFinishInv(seedA, 5, fb, rb) == missA,
        "petFinishInv matches petFinish directly on honest miss");
  std::memset(fb, 0, sizeof fb);
  std::memset(rb, 0, sizeof rb);
  check(fow::petFinishInv(seedA, 5, fb, rb) == 0,
        "petFinishInv rejects forged all-zero set and response (returns 0, unlike raw petFinish)");

  // Fixed-base dummy rotates with round and passes pointAcceptable.
  uint8_t d1[32], d2[32], d3[32];
  check(fow::dummyPointBase(seedA, 5, 0, d1) && fow::dummyPointBase(seedA, 6, 0, d2) &&
            fow::dummyPointBase(seedA, 5, 1, d3),
        "dummyPointBase builds");
  check(fow::pointAcceptable(d1) && fow::pointAcceptable(d2) && fow::pointAcceptable(d3),
        "fixed-base dummies pass pointAcceptable");
  check(std::memcmp(d1, d2, 32) != 0 && std::memcmp(d1, d3, 32) != 0,
        "fixed-base dummies rotate with both round and slot index");
  pass("point acceptance gate, scalarInvModL, single-ladder petFinishInv, and fixed-base dummies");
}

struct DchCommitCtx {
  uint8_t seat;
  uint16_t round;
  uint8_t want[32];
};

bool matchesDchCommit(const uint8_t cand[fow::SIL_BOX_BYTES], void* rawCtx) {
  const auto* c = static_cast<const DchCommitCtx*>(rawCtx);
  uint8_t pre[4 + 1 + 2 + fow::SIL_BOX_BYTES];
  pre[0] = 'D'; pre[1] = 'C'; pre[2] = 'H'; pre[3] = '1';
  pre[4] = c->seat;
  pre[5] = static_cast<uint8_t>(c->round);
  pre[6] = static_cast<uint8_t>(c->round >> 8);
  std::memcpy(pre + 7, cand, fow::SIL_BOX_BYTES);
  uint8_t digest[32];
  fow::sha256(pre, sizeof(pre), digest);
  return std::memcmp(digest, c->want, 32) == 0;
}

void testSealedEnvelopeSilentReadAndWireV8Fixture() {
  // Pinned fixture from Dungeon Channel wire v8 (blob/rules.wasm sha256 79e88e71...):
  // mapSeed = 0x5EED1234, round = 7.
  // Observer (seat 0) at spawn 0 = (21, 10) facing West has 23 visible beam tiles;
  // victim (seat 1) at (18, 7) (Morton 541) lies inside that beam.
  uint8_t obsMaster0[32], vicMaster0[32], obsSil[32], vicSil[32];
  for (int i = 0; i < 32; ++i) {
    obsMaster0[i] = static_cast<uint8_t>(0x10 + i);
    vicMaster0[i] = static_cast<uint8_t>(0x50 + i);
  }
  check(fow::silSeedFromMaster(obsMaster0, obsSil) && fow::silSeedFromMaster(vicMaster0, vicSil),
        "silSeedFromMaster derives both silSeeds");

  uint8_t wantObsSil[32], wantVicSil[32];
  hexTo("287233c9d943144909dafe89bda78da53a6a01c17ec5699bdca7dfa000d81df7", wantObsSil, 32);
  hexTo("3a7f1aaa0fffb090e09dbc593ece946e5c0aeb9d50e2f85450a9edbcb22e8cac", wantVicSil, 32);
  check(std::memcmp(obsSil, wantObsSil, 32) == 0 && std::memcmp(vicSil, wantVicSil, 32) == 0,
        "silSeedFromMaster matches Dungeon Channel wire-v8 fixture");

  // Invalid role must be refused.
  uint8_t tmp[32];
  check(!fow::silScalar(obsSil, 7, 'N', tmp) && !fow::silScalar(obsSil, 7, 'P', tmp),
        "silScalar refuses roles other than 'G' and 'H'");

  const uint16_t obsBeam[] = {
      541, 578, 584, 586, 577, 579, 585, 587, 609, 238, 580, 582,
      588, 590, 612, 614, 581, 583, 589, 591, 613, 594, 600};
  const int nBeam = static_cast<int>(sizeof(obsBeam) / sizeof(obsBeam[0]));
  check(nBeam == 23, "wire-v8 observer beam has 23 tiles");

  uint8_t obsT[fow::SIL_SET_BYTES];
  check(fow::silBuildSet(obsSil, 7, obsBeam, nBeam, obsT) == fow::SIL_SET_BYTES,
        "silBuildSet produces 1,024-byte merged sight/lock set T");
  check(fow::silBuildSet(obsSil, 7, obsBeam, fow::SIL_PAD + 1, obsT) == -1,
        "silBuildSet refuses count > SIL_PAD (32)");

  uint8_t tDigest[32], wantTDigest[32];
  fow::sha256(obsT, sizeof(obsT), tDigest);
  hexTo("6316e72e11e6ad59993040d78bdada01ab196aff4487e5a8e3f88f64fd68bdba", wantTDigest, 32);
  check(std::memcmp(tDigest, wantTDigest, 32) == 0,
        "SIL SET T MATCHES DUNGEON CHANNEL WIRE-V8 BLOB BYTE-FOR-BYTE");

  uint8_t vicQ[32], wantVicQ[32];
  check(fow::silVictimPoint(vicSil, 7, 541, vicQ), "silVictimPoint builds victim Q");
  hexTo("3c5f9f29c903d6a60431229884da9c3e17d8a05ba376f3188ac84b729230d678", wantVicQ, 32);
  check(std::memcmp(vicQ, wantVicQ, 32) == 0,
        "VICTIM Q MATCHES DUNGEON CHANNEL WIRE-V8 BLOB BYTE-FOR-BYTE");

  uint8_t opening[fow::SIL_BOX_BYTES], wantBankHash[32], wantCommit[32];
  hexTo("12070019487aecb0b49a82968ddf62399c508b", opening, fow::SIL_BOX_BYTES);
  hexTo("87e44db2e7ed46ee09b7607b5b5b270b5cd74df79e121b0d46aaab2f27ed5a9d", wantBankHash, 32);
  hexTo("e07e82ba3794cf159582f5ac3889be25e3381ea8c98dd34744fc9315a881cd65", wantCommit, 32);

  uint8_t bank[fow::SIL_BANK_BYTES], bankHash[32];
  check(fow::silBoxBank(vicSil, 7, obsT, 1, 0, opening, bank) == fow::SIL_BANK_BYTES,
        "silBoxBank builds 608-byte encrypted opening bank");
  fow::sha256(bank, sizeof(bank), bankHash);
  check(std::memcmp(bankHash, wantBankHash, 32) == 0,
        "608-BYTE BOX BANK MATCHES DUNGEON CHANNEL WIRE-V8 BLOB BYTE-FOR-BYTE");

  // Observer silently opens the victim's opening with ONE ladder and checks the commitment.
  uint8_t pad[fow::SIL_BOX_BYTES], recovered[fow::SIL_BOX_BYTES] = {0};
  check(fow::silObserverPad(obsSil, 7, vicQ, 1, 0, pad),
        "silObserverPad derives single 19-byte opening key");
  DchCommitCtx ctx{1, 7, {}};
  std::memcpy(ctx.want, wantCommit, 32);
  check(fow::silOpenBank(pad, bank, matchesDchCommit, &ctx, recovered) == 1 &&
            std::memcmp(recovered, opening, fow::SIL_BOX_BYTES) == 0,
        "OBSERVER SILENTLY RECOVERS VICTIM'S EXACT 19-BYTE OPENING");

  // Out-of-beam victim (element 999 not in obsBeam): observer's key opens nothing.
  uint8_t outQ[32], outPad[fow::SIL_BOX_BYTES], outRec[fow::SIL_BOX_BYTES] = {0};
  check(fow::silVictimPoint(vicSil, 7, 999, outQ) &&
            fow::silObserverPad(obsSil, 7, outQ, 1, 0, outPad),
        "out-of-beam victim Q and observer pad build");
  check(fow::silOpenBank(outPad, bank, matchesDchCommit, &ctx, outRec) == 0,
        "out-of-beam observer recovers nothing from the 608-byte bank");

  // Domain binding: wrong observer ID or wrong round yields a different pad and opens nothing.
  uint8_t wrongObsPad[fow::SIL_BOX_BYTES], wrongRoundPad[fow::SIL_BOX_BYTES];
  check(fow::silObserverPad(obsSil, 7, vicQ, 1, 2, wrongObsPad) &&
            fow::silObserverPad(obsSil, 8, vicQ, 1, 0, wrongRoundPad),
        "mismatched observer/round pads build");
  check(fow::silOpenBank(wrongObsPad, bank, matchesDchCommit, &ctx, outRec) == 0 &&
            fow::silOpenBank(wrongRoundPad, bank, matchesDchCommit, &ctx, outRec) == 0,
        "bank is bound to (victim, observer, round) and fails to open under wrong seat or round");

  // Point-gate refusal: forged zero in observerT or victimQ is rejected.
  uint8_t badT[fow::SIL_SET_BYTES];
  std::memcpy(badT, obsT, sizeof(badT));
  std::memset(badT + 5 * 32, 0, 32);
  check(fow::silBoxBank(vicSil, 7, badT, 1, 0, opening, bank) == -1,
        "silBoxBank refuses an observerT containing a forged zero point");
  const uint8_t zeroQ[32] = {0};
  check(!fow::silObserverPad(obsSil, 7, zeroQ, 1, 0, pad),
        "silObserverPad refuses a forged zero victimQ");

  // Boundary cases, null arguments, callback scan count / first-match / unchanged miss output,
  // and overlapping input/output buffers.
  {
    uint8_t emptyT[fow::SIL_SET_BYTES], fullT[fow::SIL_SET_BYTES];
    uint16_t fullElems[fow::SIL_PAD];
    for (int i = 0; i < fow::SIL_PAD; ++i) fullElems[i] = static_cast<uint16_t>(100 + i);
    check(fow::silBuildSet(obsSil, 0, nullptr, 0, emptyT) == fow::SIL_SET_BYTES &&
              fow::silBuildSet(obsSil, 65535, fullElems, fow::SIL_PAD, fullT) == fow::SIL_SET_BYTES,
          "silBuildSet accepts empty (count=0, null elements) and full (count=32) at rounds 0 & 65535");
    check(fow::silBuildSet(obsSil, 7, obsBeam, -1, emptyT) == -1 &&
              fow::silBuildSet(obsSil, 7, nullptr, 1, emptyT) == -1 &&
              fow::silBuildSet(nullptr, 7, obsBeam, 1, emptyT) == -1 &&
              fow::silBuildSet(obsSil, 7, obsBeam, 1, nullptr) == -1,
          "silBuildSet refuses negative count, missing elements, and null pointers");
    // Round 0 and 65535 end-to-end silent read.
    for (uint16_t rBound : {uint16_t(0), uint16_t(65535)}) {
      uint8_t tB[fow::SIL_SET_BYTES], qB[32], bkB[fow::SIL_BANK_BYTES], pB[fow::SIL_BOX_BYTES];
      check(fow::silBuildSet(obsSil, rBound, fullElems, fow::SIL_PAD, tB) == fow::SIL_SET_BYTES &&
                fow::silVictimPoint(vicSil, rBound, fullElems[17], qB) &&
                fow::silBoxBank(vicSil, rBound, tB, 1, 0, opening, bkB) == fow::SIL_BANK_BYTES &&
                fow::silObserverPad(obsSil, rBound, qB, 1, 0, pB),
            "silent read builds cleanly at round boundaries 0 and 65535");
      struct EqCtx { const uint8_t* want; int calls; };
      EqCtx ec{opening, 0};
      auto eqMatch = [](const uint8_t cand[fow::SIL_BOX_BYTES], void* p) -> bool {
        auto* e = static_cast<EqCtx*>(p);
        ++e->calls;
        return std::memcmp(cand, e->want, fow::SIL_BOX_BYTES) == 0;
      };
      uint8_t recB[fow::SIL_BOX_BYTES] = {0};
      check(fow::silOpenBank(pB, bkB, eqMatch, &ec, recB) == 1 && ec.calls == fow::SIL_PAD &&
                std::memcmp(recB, opening, fow::SIL_BOX_BYTES) == 0,
            "silOpenBank invokes callback exactly SIL_PAD (32) times and recovers opening");
    }
    // Null ctx with stateless callback, unchanged outOpening on miss, and first-match selection.
    uint8_t sentinel[fow::SIL_BOX_BYTES];
    std::memset(sentinel, 0xCC, sizeof sentinel);
    auto neverMatch = [](const uint8_t[fow::SIL_BOX_BYTES], void*) -> bool { return false; };
    check(fow::silOpenBank(pad, bank, neverMatch, nullptr, sentinel) == 0,
          "silOpenBank accepts null ctx and returns 0 on miss");
    int untouched = 1;
    for (int i = 0; i < fow::SIL_BOX_BYTES; ++i) if (sentinel[i] != 0xCC) untouched = 0;
    check(untouched == 1, "silOpenBank leaves outOpening untouched on miss");
    check(fow::silOpenBank(nullptr, bank, neverMatch, nullptr, sentinel) == -1 &&
              fow::silOpenBank(pad, nullptr, neverMatch, nullptr, sentinel) == -1 &&
              fow::silOpenBank(pad, bank, nullptr, nullptr, sentinel) == -1 &&
              fow::silOpenBank(pad, bank, neverMatch, nullptr, nullptr) == -1,
          "silOpenBank refuses null pad, bank, matches, or outOpening");
    {
      uint8_t twoBank[fow::SIL_BANK_BYTES] = {0};
      uint8_t zeroPad[fow::SIL_BOX_BYTES] = {0};
      twoBank[3 * fow::SIL_BOX_BYTES] = 0xAA;
      twoBank[9 * fow::SIL_BOX_BYTES] = 0xBB;
      auto nonzeroFirst = [](const uint8_t c[fow::SIL_BOX_BYTES], void*) -> bool {
        return c[0] != 0;
      };
      uint8_t pick[fow::SIL_BOX_BYTES] = {0};
      check(fow::silOpenBank(zeroPad, twoBank, nonzeroFirst, nullptr, pick) == 1 && pick[0] == 0xAA,
            "silOpenBank selects the first matching slot when multiple slots match");
    }
    // Overlapping input/output buffers: staging prevents corruption.
    uint8_t aliasT[fow::SIL_SET_BYTES];
    std::memcpy(aliasT, obsSil, 32);
    check(fow::silBuildSet(aliasT, 7, obsBeam, nBeam, aliasT) == fow::SIL_SET_BYTES &&
              std::memcmp(aliasT, obsT, fow::SIL_SET_BYTES) == 0,
          "silBuildSet tolerates silSeed == outT aliasing safely");
    uint8_t aliasBank[fow::SIL_BANK_BYTES];
    std::memcpy(aliasBank, opening, fow::SIL_BOX_BYTES);
    uint8_t cleanBank[fow::SIL_BANK_BYTES];
    check(fow::silBoxBank(vicSil, 7, obsT, 1, 0, opening, cleanBank) == fow::SIL_BANK_BYTES &&
              fow::silBoxBank(vicSil, 7, obsT, 1, 0, aliasBank, aliasBank) == fow::SIL_BANK_BYTES &&
              std::memcmp(aliasBank, cleanBank, fow::SIL_BANK_BYTES) == 0,
          "silBoxBank tolerates opening == outBank aliasing safely");
  }

  pass("sealed-envelope silent read and Dungeon Channel wire-v8 fixture");
}

void testTheBitIsRight() {
  // Two parties. A's element is 100, B's is 200. The relation is symmetric by
  // construction here: each set either contains the other's element or does not.
  uint8_t seedA[32], seedB[32];
  for (int i = 0; i < 32; ++i) { seedA[i] = (uint8_t)(0x11 + i); seedB[i] = (uint8_t)(0x77 + i); }

  const uint16_t aElem = 100, bElem = 200;
  const int setLen = fow::PET_BUILD_BYTES - 32;
  static uint8_t fa[fow::PET_BUILD_BYTES], fb[fow::PET_BUILD_BYTES];
  uint8_t ra[32], rb[32];

  // IN SIGHT: each set contains the other's element.
  {
    const uint16_t setA[] = {aElem, bElem, 300};
    const uint16_t setB[] = {bElem, aElem, 400};
    check(fow::petBuild(seedA, 5, aElem, setA, 3, fa) == fow::PET_BUILD_BYTES &&
          fow::petBuild(seedB, 5, bElem, setB, 3, fb) == fow::PET_BUILD_BYTES,
          "both flights build");
    check(fow::petRespond(seedA, 5, fb + setLen, ra) == 0 &&
          fow::petRespond(seedB, 5, fa + setLen, rb) == 0, "both respond");
    const int bitA = fow::petFinish(seedA, 5, fb, rb);
    const int bitB = fow::petFinish(seedB, 5, fa, ra);
    check(bitA == 1 && bitB == 1, "MUTUAL MEMBERSHIP GIVES THE BIT 1, BOTH SIDES");
  }

  // OUT OF SIGHT: neither set contains the other's element.
  {
    const uint16_t setA[] = {aElem, 300, 301};
    const uint16_t setB[] = {bElem, 400, 401};
    fow::petBuild(seedA, 5, aElem, setA, 3, fa);
    fow::petBuild(seedB, 5, bElem, setB, 3, fb);
    fow::petRespond(seedA, 5, fb + setLen, ra);
    fow::petRespond(seedB, 5, fa + setLen, rb);
    check(fow::petFinish(seedA, 5, fb, rb) == 0 &&
          fow::petFinish(seedB, 5, fa, ra) == 0, "no membership gives the bit 0, both sides");
  }

  // CONSTANT SHAPE: a one-element set and a full one produce the same byte count,
  // which is what stops the message length leaking the set size.
  {
    const uint16_t one[] = {aElem};
    static uint16_t many[fow::PET_PAD];
    for (int i = 0; i < fow::PET_PAD; ++i) many[i] = (uint16_t)(1000 + i);
    check(fow::petBuild(seedA, 5, aElem, one, 1, fa) ==
              fow::petBuild(seedA, 5, aElem, many, fow::PET_PAD, fb),
          "a 1-element set and a full one are the same length");
    check(fow::petBuild(seedA, 5, aElem, many, fow::PET_PAD + 1, fa) == -1,
          "and a set larger than the pad is refused, not truncated");
  }

  // FRESH EVERY ROUND: the same set at a different round is a different flight.
  // This is a byte compare only; the paper claims no cross-round theorem.
  {
    const uint16_t setA[] = {aElem, bElem};
    fow::petBuild(seedA, 5, aElem, setA, 2, fa);
    fow::petBuild(seedA, 6, aElem, setA, 2, fb);
    check(std::memcmp(fa, fb, fow::PET_BUILD_BYTES) != 0,
          "the same set at the next round differs byte-wise");
  }
  pass("honest membership and fixed payload sizes");
}

void testDirectedResultsAndInputBoundaries() {
  uint8_t seedA[32] = {1}, seedB[32] = {2};
  uint8_t fa[fow::PET_BUILD_BYTES], fb[fow::PET_BUILD_BYTES], ra[32], rb[32];
  const uint16_t setA[] = {0, 65535}, setB[] = {65535};
  const int qOffset = fow::PET_PAD * 32;
  for (uint16_t round : {uint16_t(0), uint16_t(65535)}) {
    check(fow::petBuild(seedA, round, 0, setA, 2, fa) == fow::PET_BUILD_BYTES &&
          fow::petBuild(seedB, round, 65535, setB, 1, fb) == fow::PET_BUILD_BYTES,
          "boundary elements and rounds build");
    fow::petRespond(seedA, round, fb + qOffset, ra);
    fow::petRespond(seedB, round, fa + qOffset, rb);
    check(fow::petFinish(seedA, round, fb, rb) == 0 &&
          fow::petFinish(seedB, round, fa, ra) == 1,
          "a directional relation gives different correct results");
  }
  const uint16_t reversed[] = {65535, 0};
  fow::petBuild(seedA, 65535, 0, reversed, 2, fb);
  check(std::memcmp(fa, fb, sizeof fa) == 0, "enumeration order does not change the flight");
  check(fow::petBuild(seedA, 0, 0, nullptr, 0, fb) == fow::PET_BUILD_BYTES,
        "an empty set builds with a null element pointer");
  fow::petBuild(seedB, 0, 65535, setB, 1, fa);
  fow::petRespond(seedA, 0, fa + qOffset, ra);
  check(fow::petFinish(seedB, 0, fb, ra) == 0, "an empty set has no membership");
  check(fow::petBuild(seedA, 0, 0, nullptr, 1, fa) == -1 &&
        fow::petBuild(seedA, 0, 0, setA, -1, fa) == -1,
        "missing elements and negative counts are refused");

  // Counterexamples delimit the paper's claims; the raw API is not a referee.
  const uint16_t duplicates[] = {0, 0};
  fow::petBuild(seedA, 0, 0, duplicates, 2, fa);
  int matches = 0;
  for (int i = 0; i < fow::PET_PAD; ++i)
    if (std::memcmp(fa + i * 32, fa + qOffset, 32) == 0) ++matches;
  check(matches == 2, "duplicate multiplicity and query/set overlap are visible");
  std::memset(fb, 0, sizeof fb);
  std::memset(rb, 0, sizeof rb);
  check(fow::petFinish(seedA, 0, fb, rb) == 1,
        "a forged zero set and response force a positive raw result");
  pass("directed correctness, input boundaries and explicit leakage examples");
}

void testHistoricalDungeonchannelVector() {
  // Historical fixture from Dungeon Channel revision 1ad3b7f (2026-08-01 14:54
  // UTC, the 128x128 map): spawn 0 = tile (120, 5) of map seed 0x5EED1234, round 7,
  // the omnidirectional radius-6 line-of-sight set of that tile as Morton codes,
  // in the game's own enumeration order. That revision's test suite pinned the same
  // root over these inputs. This test loads no map, rules or hosted WASM.
  uint8_t seed[32];
  for (int i = 0; i < 32; ++i) seed[i] = (uint8_t)(0xA0 + i);
  const uint16_t own = 10897;  // morton((120, 5)), 14 bits
  const uint16_t elems[] = {
      10790, 10796, 10798, 10884, 10886, 10892, 10894, 10791, 10797, 10799, 10885,
      10887, 10893, 10895, 10802, 10808, 10810, 10896, 10898, 10904, 10906, 10777,
      10779, 10801, 10803, 10809, 10811, 10897, 10899, 10905, 10907, 10806, 10812,
      10814, 10900, 10902, 10908, 10910, 10807, 10813, 10815, 10901, 10903, 10909,
      10911, 10850, 10856, 10858, 10944, 10946, 10952, 10954, 10945, 10948, 10949};
  const int n = (int)(sizeof(elems) / sizeof(elems[0]));
  check(n == 55, "the historical visible set had 55 elements");

  static uint8_t f1[fow::PET_BUILD_BYTES];
  check(fow::petBuild(seed, 7, own, elems, n, f1) == fow::PET_BUILD_BYTES,
        "the flight builds");

  uint8_t digest[32], wantDigest[32];
  fow::sha256(f1, fow::PET_BUILD_BYTES, digest);
  hexTo("106e8a31ba80abcab999bd08fd7637eba04c87232637416d74d325f0b541b7d9", wantDigest, 32);
  char hex[65];
  hexOf(digest, 32, hex);
  if (std::memcmp(digest, wantDigest, 32) != 0) std::printf("  got sha256(flight1) %s\n", hex);
  check(std::memcmp(digest, wantDigest, 32) == 0,
        "flight digest matches the historical fixture");

  uint8_t wantQ[32];
  hexTo("2ec31f4c132caefd3a05ae1a5fc40974437417b36dd7efde2e6d493c4d551417", wantQ, 32);
  check(std::memcmp(f1 + fow::PET_PAD * 32, wantQ, 32) == 0, "and Q matches");

  uint8_t r[32], wantR[32];
  fow::petRespond(seed, 7, f1 + fow::PET_PAD * 32, r);
  hexTo("fc91185d3b6994fda37920ebe2473849321249ca4d345bfedffde2319a73b12b", wantR, 32);
  check(std::memcmp(r, wantR, 32) == 0, "and the flight-2 response matches");

  uint8_t fh[32], wantFh[32];
  fow::petFlightHash(f1, r, fh);
  hexTo("81fdba4d86cb4be4dfc44adc3822dc9fce9bb06026316c8eedd3a6e9e1448fca", wantFh, 32);
  check(std::memcmp(fh, wantFh, 32) == 0, "and the commitment root matches");

  // Its own element is in its own set, so the historical self-test bit is 1.
  check(fow::petFinish(seed, 7, f1, r) == 1, "and the bit agrees");
  pass("matches the Dungeon Channel fixture of revision 1ad3b7f (2026-08-01)");
}


void testTheCommitmentIsAMerkleRoot() {
  // The commitment over a flight is a Merkle root rather than a flat hash, so a
  // dispute can prove ONE element without shipping the other 129. That is only worth
  // anything if the tree is rigid, so it is attacked here rather than exercised:
  // every used leaf must prove, no leaf may prove at the wrong index or against
  // another flight, and no tampered path or leaf may pass.
  uint8_t seedA[32], seedB[32];
  for (int i = 0; i < 32; ++i) { seedA[i] = (uint8_t)(0x11 + i); seedB[i] = (uint8_t)(0x77 + i); }
  const uint16_t setA[] = {100, 200, 300};
  const uint16_t setB[] = {200, 100, 400};
  const int setLen = fow::PET_BUILD_BYTES - 32;
  static uint8_t fa[fow::PET_BUILD_BYTES], fb[fow::PET_BUILD_BYTES];
  fow::petBuild(seedA, 5, 100, setA, 3, fa);
  fow::petBuild(seedB, 5, 200, setB, 3, fb);
  uint8_t ra[32], rb[32];
  fow::petRespond(seedA, 5, fb + setLen, ra);
  fow::petRespond(seedB, 5, fa + setLen, rb);

  uint8_t rootA[32], rootB[32];
  fow::petFlightHash(fa, ra, rootA);
  fow::petFlightHash(fb, rb, rootB);
  check(std::memcmp(rootA, rootB, 32) != 0, "different flights give different roots");

  int proved = 0;
  for (int i = 0; i < fow::PET_LEAVES_USED; ++i) {
    uint8_t path[fow::PET_MERKLE_PATH_BYTES];
    check(fow::petMerklePath(fa, ra, i, path) == 0, "a path builds");
    const uint8_t* leaf = (i < fow::PET_PAD) ? fa + i * 32
                        : (i == fow::PET_LEAF_Q) ? fa + fow::PET_PAD * 32 : ra;
    if (fow::petMerkleVerify(i, leaf, path, rootA) == 1) ++proved;
  }
  check(proved == fow::PET_LEAVES_USED,
        "EVERY USED LEAF PROVES: all 128 set entries, Q, and R");

  {
    uint8_t path[fow::PET_MERKLE_PATH_BYTES];
    fow::petMerklePath(fa, ra, 7, path);
    check(fow::petMerkleVerify(7, fa + 7 * 32, path, rootA) == 1, "leaf 7 proves at 7");
    check(fow::petMerkleVerify(8, fa + 7 * 32, path, rootA) == 0,
          "the same leaf does not prove at another index");
    check(fow::petMerkleVerify(3, fa + 3 * 32, path, rootB) == 0,
          "and a path does not prove against another flight's root");
  }

  {
    uint8_t path[fow::PET_MERKLE_PATH_BYTES];
    fow::petMerklePath(fa, ra, 11, path);
    int accepted = 0;
    for (int b = 0; b < fow::PET_MERKLE_PATH_BYTES; ++b) {
      uint8_t bad[fow::PET_MERKLE_PATH_BYTES];
      std::memcpy(bad, path, sizeof bad);
      bad[b] ^= 0x01;
      if (fow::petMerkleVerify(11, fa + 11 * 32, bad, rootA) != 0) ++accepted;
    }
    check(accepted == 0, "every single-byte tamper of a path is rejected");
  }

  // R is inside the tree, which is the point: answering with a doctored response
  // flips a peer's bit without touching the set, and needs no guess about where the
  // peer is, so it has to be attributable too.
  {
    uint8_t other[32], rootOther[32];
    std::memcpy(other, ra, 32);
    other[0] ^= 0x01;
    fow::petFlightHash(fa, other, rootOther);
    check(std::memcmp(rootA, rootOther, 32) != 0,
          "changing only the flight-2 response changes the root");
  }
  pass("all used Merkle leaves open and tested tampered witnesses fail");
}

}  // namespace

int main() {
  std::printf("=== the blinded sighting test ===\n");
  testRfc7748Vectors();
  testHashToCurveLandsInThePrimeOrderSubgroup();
  testPointAcceptanceGateAndInverseFinishing();
  testTheBitIsRight();
  testDirectedResultsAndInputBoundaries();
  testTheCommitmentIsAMerkleRoot();
  testHistoricalDungeonchannelVector();
  testSealedEnvelopeSilentReadAndWireV8Fixture();
  std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
  if (g_failures) { std::printf("FAILED\n"); return 1; }
  std::printf("OK\n");
  return 0;
}
