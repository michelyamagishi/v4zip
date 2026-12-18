import Std.Tactic.BVDecide

namespace V4ZipProofs

abbrev reverse16Dibits (w : BitVec 32) : BitVec 32 :=
  let x1 := ((w >>> 2) &&& 0x33333333#32) ||| ((w &&& 0x33333333#32) <<< 2)
  let x2 := ((x1 >>> 4) &&& 0x0F0F0F0F#32) ||| ((x1 &&& 0x0F0F0F0F#32) <<< 4)
  let x3 := ((x2 >>> 8) &&& 0x00FF00FF#32) ||| ((x2 &&& 0x00FF00FF#32) <<< 8)
  (x3 >>> 16) ||| (x3 <<< 16)

abbrev applyV4_16mer (w : BitVec 32) (op : BitVec 2) : BitVec 32 :=
  let w1 := if (op &&& 1#2) == 1#2 then reverse16Dibits w else w
  if (op &&& 2#2) == 2#2 then w1 ^^^ 0xFFFFFFFF#32 else w1

theorem v4_group_involution (g : BitVec 2) : g ^^^ g = 0#2 := by
  bv_decide

theorem v4_relative_orientation_recovery (cur prev : BitVec 2) :
    cur ^^^ (cur ^^^ prev) = prev := by
  bv_decide

theorem reverse16Dibits_involution (w : BitVec 32) :
    reverse16Dibits (reverse16Dibits w) = w := by
  bv_decide

theorem reverse16Dibits_commutes_complement (w : BitVec 32) :
    reverse16Dibits (w ^^^ 0xFFFFFFFF#32) = (reverse16Dibits w) ^^^ 0xFFFFFFFF#32 := by
  bv_decide

theorem v4_16mer_group_homomorphism (w : BitVec 32) (g1 g2 : BitVec 2) :
    applyV4_16mer (applyV4_16mer w g1) g2 = applyV4_16mer w (g1 ^^^ g2) := by
  bv_decide

theorem v4_16mer_action_involution (w : BitVec 32) (g : BitVec 2) :
    applyV4_16mer (applyV4_16mer w g) g = w := by
  bv_decide

abbrev canonicalV4Word (w : BitVec 32) : BitVec 32 :=
  let w0 := applyV4_16mer w 0#2
  let w1 := applyV4_16mer w 1#2
  let w2 := applyV4_16mer w 2#2
  let w3 := applyV4_16mer w 3#2
  let m01 := if w0 <= w1 then w0 else w1
  let m23 := if w2 <= w3 then w2 else w3
  if m01 <= m23 then m01 else m23

theorem canonicalV4Word_orbit_invariant (w : BitVec 32) (g : BitVec 2) :
    canonicalV4Word (applyV4_16mer w g) = canonicalV4Word w := by
  bv_decide

abbrev encodeKimura (refBase tgtBase : BitVec 2) : BitVec 2 :=
  let d := refBase ^^^ tgtBase
  if d == 2#2 then 0#2
  else if d == 1#2 then 1#2
  else 2#2

abbrev decodeKimura (refBase code : BitVec 2) : BitVec 2 :=
  if code == 0#2 then refBase ^^^ 2#2
  else if code == 1#2 then refBase ^^^ 1#2
  else refBase ^^^ 3#2

theorem kimura_decode_encode_exact (refBase tgtBase : BitVec 2) :
    refBase != tgtBase → decodeKimura refBase (encodeKimura refBase tgtBase) = tgtBase := by
  bv_decide

theorem kimura_encode_decode_exact (refBase code : BitVec 2) :
    code < 3#2 →
      decodeKimura refBase code != refBase ∧
      encodeKimura refBase (decodeKimura refBase code) = code := by
  bv_decide

theorem kimura_transition_iff_code_zero (refBase tgtBase : BitVec 2) :
    refBase != tgtBase → ((encodeKimura refBase tgtBase == 0#2) ↔ (refBase ^^^ tgtBase == 2#2)) := by
  bv_decide

abbrev xorShift16 (x : BitVec 32) : BitVec 32 :=
  x ^^^ (x >>> 16)

abbrev xorShift15 (x : BitVec 32) : BitVec 32 :=
  x ^^^ (x >>> 15)

abbrev unxorShift15 (y : BitVec 32) : BitVec 32 :=
  y ^^^ (y >>> 15) ^^^ (y >>> 30)

theorem xorShift16_involution (x : BitVec 32) :
    xorShift16 (xorShift16 x) = x := by
  bv_decide

theorem xorShift15_left_inverse (x : BitVec 32) :
    unxorShift15 (xorShift15 x) = x := by
  bv_decide

theorem xorShift15_right_inverse (y : BitVec 32) :
    xorShift15 (unxorShift15 y) = y := by
  bv_decide

theorem mul_const1_left_inverse (x : BitVec 32) :
    (x * 0x7feb352d#32) * 0x1d69e2a5#32 = x := by
  rw [BitVec.mul_assoc]
  have h : (0x7feb352d#32 * 0x1d69e2a5#32) = 1#32 := rfl
  rw [h, BitVec.mul_one]

theorem mul_const1_right_inverse (y : BitVec 32) :
    (y * 0x1d69e2a5#32) * 0x7feb352d#32 = y := by
  rw [BitVec.mul_assoc]
  have h : (0x1d69e2a5#32 * 0x7feb352d#32) = 1#32 := rfl
  rw [h, BitVec.mul_one]

theorem mul_const2_left_inverse (x : BitVec 32) :
    (x * 0x846ca68b#32) * 0x43021123#32 = x := by
  rw [BitVec.mul_assoc]
  have h : (0x846ca68b#32 * 0x43021123#32) = 1#32 := rfl
  rw [h, BitVec.mul_one]

theorem mul_const2_right_inverse (y : BitVec 32) :
    (y * 0x43021123#32) * 0x846ca68b#32 = y := by
  rw [BitVec.mul_assoc]
  have h : (0x43021123#32 * 0x846ca68b#32) = 1#32 := rfl
  rw [h, BitVec.mul_one]

def bijectiveMix32 (x0 : BitVec 32) : BitVec 32 :=
  xorShift16 ((xorShift15 ((xorShift16 x0) * 0x7feb352d#32)) * 0x846ca68b#32)

def bijectiveUnmix32 (y0 : BitVec 32) : BitVec 32 :=
  xorShift16 ((unxorShift15 ((xorShift16 y0) * 0x43021123#32)) * 0x1d69e2a5#32)

theorem bijectiveMix32_left_inverse (w : BitVec 32) :
    bijectiveUnmix32 (bijectiveMix32 w) = w := by
  unfold bijectiveMix32 bijectiveUnmix32
  rw [xorShift16_involution]
  rw [mul_const2_left_inverse]
  rw [xorShift15_left_inverse]
  rw [mul_const1_left_inverse]
  rw [xorShift16_involution]

theorem bijectiveMix32_right_inverse (h : BitVec 32) :
    bijectiveMix32 (bijectiveUnmix32 h) = h := by
  unfold bijectiveMix32 bijectiveUnmix32
  rw [xorShift16_involution]
  rw [mul_const1_right_inverse]
  rw [xorShift15_right_inverse]
  rw [mul_const2_right_inverse]
  rw [xorShift16_involution]

theorem bijectiveMix32_injective (w1 w2 : BitVec 32)
    (heq : bijectiveMix32 w1 = bijectiveMix32 w2) : w1 = w2 := by
  have h1 : bijectiveUnmix32 (bijectiveMix32 w1) = bijectiveUnmix32 (bijectiveMix32 w2) :=
    congrArg bijectiveUnmix32 heq
  rw [bijectiveMix32_left_inverse, bijectiveMix32_left_inverse] at h1
  exact h1

def globalSetIndex21 (w : BitVec 32) : BitVec 32 :=
  (bijectiveMix32 w) &&& 0x001FFFFF#32

def globalSlotEntry64 (w : BitVec 32) (packed53 : BitVec 64) : BitVec 64 :=
  let tag11 : BitVec 64 := ((bijectiveMix32 w) >>> 21).zeroExtend 64
  (tag11 <<< 53) ||| (packed53 &&& 0x001FFFFFFFFFFFFF#64)

def globalSlotTag11 (slot : BitVec 64) : BitVec 32 :=
  (slot >>> 53).truncate 32

theorem split21_11_reconstructs_mix (h1 h2 : BitVec 32) :
    (h1 &&& 0x001FFFFF#32) = (h2 &&& 0x001FFFFF#32) →
    (h1 >>> 21) = (h2 >>> 21) →
    h1 = h2 := by
  bv_decide

theorem slot_extracts_exact_tag11_of_hash (h : BitVec 32) (packed53 : BitVec 64) :
    (((h >>> 21).zeroExtend 64 <<< 53 ||| (packed53 &&& 0x001FFFFFFFFFFFFF#64)) >>> 53).truncate 32 =
      (h >>> 21) := by
  bv_decide

theorem slot_extracts_exact_tag11 (w : BitVec 32) (packed53 : BitVec 64) :
    globalSlotTag11 (globalSlotEntry64 w packed53) = ((bijectiveMix32 w) >>> 21) := by
  unfold globalSlotTag11 globalSlotEntry64
  exact slot_extracts_exact_tag11_of_hash (bijectiveMix32 w) packed53

theorem globalFounderSet8_zero_false_positives
    (w1 w2 : BitVec 32) (p1 p2 : BitVec 64)
    (h_set : globalSetIndex21 w1 = globalSetIndex21 w2)
    (h_tag : globalSlotTag11 (globalSlotEntry64 w1 p1) = globalSlotTag11 (globalSlotEntry64 w2 p2)) :
    w1 = w2 := by
  rw [slot_extracts_exact_tag11, slot_extracts_exact_tag11] at h_tag
  have h_mix : bijectiveMix32 w1 = bijectiveMix32 w2 :=
    split21_11_reconstructs_mix (bijectiveMix32 w1) (bijectiveMix32 w2) h_set h_tag
  exact bijectiveMix32_injective w1 w2 h_mix

abbrev reverse32Dibits (w : BitVec 64) : BitVec 64 :=
  let x1 := ((w >>> 2) &&& 0x3333333333333333#64) ||| ((w &&& 0x3333333333333333#64) <<< 2)
  let x2 := ((x1 >>> 4) &&& 0x0F0F0F0F0F0F0F0F#64) ||| ((x1 &&& 0x0F0F0F0F0F0F0F0F#64) <<< 4)
  let x3 := ((x2 >>> 8) &&& 0x00FF00FF00FF00FF#64) ||| ((x2 &&& 0x00FF00FF00FF00FF#64) <<< 8)
  let x4 := ((x3 >>> 16) &&& 0x0000FFFF0000FFFF#64) ||| ((x3 &&& 0x0000FFFF0000FFFF#64) <<< 16)
  (x4 >>> 32) ||| (x4 <<< 32)

theorem reverse32Dibits_involution (w : BitVec 64) :
    reverse32Dibits (reverse32Dibits w) = w := by
  bv_decide

theorem reverse32Dibits_first_last_lane (w : BitVec 64) :
    ((reverse32Dibits w) &&& 3#64) = ((w >>> 62) &&& 3#64) ∧
    (((reverse32Dibits w) >>> 62) &&& 3#64) = (w &&& 3#64) := by
  bv_decide

abbrev packQuadBases (b0 b1 b2 b3 : BitVec 2) : BitVec 8 :=
  (b0.zeroExtend 8) |||
  ((b1.zeroExtend 8) <<< 2) |||
  ((b2.zeroExtend 8) <<< 4) |||
  ((b3.zeroExtend 8) <<< 6)

abbrev unpackQuadBase (byte : BitVec 8) (lane : BitVec 2) : BitVec 2 :=
  let sh : BitVec 8 := (lane.zeroExtend 8) <<< 1
  (byte >>> sh).truncate 2

theorem pack_unpack_2bit_swap_exact (b0 b1 b2 b3 : BitVec 2) :
    unpackQuadBase (packQuadBases b0 b1 b2 b3) 0#2 = b0 ∧
    unpackQuadBase (packQuadBases b0 b1 b2 b3) 1#2 = b1 ∧
    unpackQuadBase (packQuadBases b0 b1 b2 b3) 2#2 = b2 ∧
    unpackQuadBase (packQuadBases b0 b1 b2 b3) 3#2 = b3 := by
  bv_decide

abbrev mismatchMask64 (targetWord sourceWord : BitVec 64) : BitVec 64 :=
  let diff := targetWord ^^^ sourceWord
  (diff ||| (diff >>> 1)) &&& 0x5555555555555555#64

theorem mismatchMask64_zero_iff_equal (targetWord sourceWord : BitVec 64) :
    (mismatchMask64 targetWord sourceWord == 0#64) ↔ (targetWord == sourceWord) := by
  bv_decide

abbrev encodeFormat5Flags (cont pers streamOpt : Bool) : BitVec 32 :=
  (if cont then 1#32 else 0#32) |||
  (if pers then 2#32 else 0#32) |||
  (if streamOpt then 4#32 else 0#32)

abbrev legacyFormat5Flags (cont pers : Bool) : BitVec 32 :=
  (if cont then 1#32 else 0#32) |||
  (if pers then 2#32 else 0#32)

theorem format5Flags_maxCompression_bit_identical (cont pers : Bool) :
    encodeFormat5Flags cont pers false = legacyFormat5Flags cont pers := by
  cases cont <;> cases pers <;> bv_decide

theorem format5Flags_orthogonal_roundtrip (cont pers streamOpt : Bool) :
    let f := encodeFormat5Flags cont pers streamOpt
    ((f &&& ~~~7#32) == 0#32) ∧
    (((f &&& 1#32) != 0#32) = cont) ∧
    (((f &&& 2#32) != 0#32) = pers) ∧
    (((f &&& 4#32) != 0#32) = streamOpt) := by
  cases cont <;> cases pers <;> cases streamOpt <;> decide

abbrev writeFounderLane64 (word : BitVec 64) (lane : BitVec 5) (base : BitVec 2) : BitVec 64 :=
  let sh : BitVec 64 := (lane.zeroExtend 64) <<< 1
  let clrMask : BitVec 64 := ~~~(3#64 <<< sh)
  (word &&& clrMask) ||| ((base.zeroExtend 64) <<< sh)

abbrev readFounderLane64 (word : BitVec 64) (lane : BitVec 5) : BitVec 2 :=
  let sh : BitVec 64 := (lane.zeroExtend 64) <<< 1
  (word >>> sh).truncate 2

theorem decodedFounder_word_lane_roundtrip (word : BitVec 64) (lane : BitVec 5) (base : BitVec 2) :
    readFounderLane64 (writeFounderLane64 word lane base) lane = base := by
  bv_decide

theorem decodedFounder_word_lane_non_interference
    (word : BitVec 64) (lane1 lane2 : BitVec 5) (base : BitVec 2) :
    lane1 != lane2 →
    readFounderLane64 (writeFounderLane64 word lane1 base) lane2 = readFounderLane64 word lane2 := by
  bv_decide

end V4ZipProofs
