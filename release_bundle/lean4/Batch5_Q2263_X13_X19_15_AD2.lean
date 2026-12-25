-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- BATCH #5: AFFINE CLASS X^13 = N(X) * X^4 IN GF(2^6) (0x5b) AT STRICT AD = 2 (15 ANDs, 0 NOT):
--   1. Q_2263 Inv (TCHES 2026(2) Table 5, bij): 15 AND + 63 XOR + 0 NOT = 78 total, AD=2 ([6,9]), LD=16 (beats BDM 16 AND by -1 AND!)
--   2. GF(2^6) X^13 (0x5b, implem-sbox L204, bij): 15 AND + 65 XOR + 0 NOT = 80 total, AD=2 ([6,9]), LD=19 (beats L204 16 AND by -1 AND!)
--   3. GF(2^6) X^19 (0x5b, implem-sbox L208, bij): 15 AND + 65 XOR + 0 NOT = 80 total, AD=2 ([6,9]), LD=17 (beats L208 18 AND by -3 ANDs!)

set_option maxRecDepth 20000
set_option maxHeartbeats 4000000

inductive Gate where
  | and (a b : Nat) : Gate
  | xor (a b : Nat) : Gate
  | xnor (a b : Nat) : Gate
  | not (a : Nat) : Gate
  deriving Repr, DecidableEq

structure Circuit6 where
  gates : Array Gate
  outputs : Array Nat

def evalGate (w : Array Bool) : Gate -> Bool
  | Gate.and a b  => (w.getD a false) && (w.getD b false)
  | Gate.xor a b  => xor (w.getD a false) (w.getD b false)
  | Gate.xnor a b => !(xor (w.getD a false) (w.getD b false))
  | Gate.not a    => !(w.getD a false)

def evalCircuit6 (c : Circuit6) (x : Nat) : Nat :=
  let init : Array Bool := #[
    (x &&& 1) != 0, ((x >>> 1) &&& 1) != 0, ((x >>> 2) &&& 1) != 0,
    ((x >>> 3) &&& 1) != 0, ((x >>> 4) &&& 1) != 0, ((x >>> 5) &&& 1) != 0
  ]
  let wires := c.gates.foldl (fun w g => w.push (evalGate w g)) init
  let outBit (q : Nat) : Nat :=
    if wires.getD (c.outputs.getD q 0) false then (1 <<< q) else 0
  outBit 0 ||| outBit 1 ||| outBit 2 ||| outBit 3 ||| outBit 4 ||| outBit 5

def countAnd (c : Circuit6) : Nat :=
  c.gates.foldl (fun acc g => match g with | Gate.and _ _ => acc + 1 | _ => acc) 0

def countNot (c : Circuit6) : Nat :=
  c.gates.foldl (fun acc g => match g with | Gate.not _ => acc + 1 | _ => acc) 0

def isAcyclic (c : Circuit6) : Bool :=
  let (ok, _) := c.gates.foldl (fun (st : Bool × Nat) g =>
    let (ok, n) := st
    let valid := match g with
      | Gate.and a b | Gate.xor a b | Gate.xnor a b => a < n && b < n
      | Gate.not a => a < n
    (ok && valid, n + 1)
  ) (true, 6)
  ok && c.outputs.toList.all (fun o => o < 6 + c.gates.size)

def andDepth (c : Circuit6) : Nat :=
  let init : Array Nat := #[0, 0, 0, 0, 0, 0]
  let ds := c.gates.foldl (fun d g =>
    let v := match g with
      | Gate.and a b => 1 + max (d.getD a 0) (d.getD b 0)
      | Gate.xor a b | Gate.xnor a b => max (d.getD a 0) (d.getD b 0)
      | Gate.not a => d.getD a 0
    d.push v
  ) init
  c.outputs.foldl (fun m o => max m (ds.getD o 0)) 0

def matchesTable (c : Circuit6) (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun x => evalCircuit6 c x == tbl.getD x 0)

def isBijective6 (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun y => (List.range 64).any (fun x => tbl.getD x 0 == y))

def q2263InvTable : Array Nat := #[0, 1, 2, 3, 4, 8, 16, 28, 5, 32, 12, 36, 9, 63, 13, 54, 6, 61, 58, 23, 21, 48, 33, 18, 56, 37, 31, 25, 7, 26, 51, 53, 10, 20, 43, 38, 55, 44, 22, 30, 35, 11, 46, 24, 40, 27, 62, 19, 47, 39, 60, 49, 52, 42, 57, 34, 50, 14, 29, 41, 59, 15, 17, 45]
def gf64X13Table  : Array Nat := #[0, 1, 9, 17, 26, 54, 47, 55, 39, 30, 7, 24, 59, 49, 14, 15, 40, 18, 3, 46, 63, 19, 53, 35, 57, 13, 56, 36, 37, 25, 44, 21, 4, 41, 52, 23, 27, 2, 50, 8, 29, 33, 61, 48, 28, 10, 12, 6, 43, 16, 62, 5, 34, 22, 51, 42, 58, 38, 60, 31, 32, 45, 11, 20]
def gf64X19Table  : Array Nat := #[0, 1, 46, 3, 62, 5, 41, 4, 6, 12, 32, 45, 25, 37, 14, 15, 9, 17, 18, 40, 43, 16, 23, 52, 10, 28, 11, 20, 21, 44, 59, 49, 50, 8, 22, 34, 63, 19, 55, 47, 30, 39, 56, 36, 31, 60, 29, 33, 27, 2, 42, 51, 53, 35, 54, 26, 24, 7, 57, 13, 38, 58, 61, 48]

def q2263Inv_15_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 4,
  Gate.xor 0 2,
  Gate.xor 6 7,
  Gate.xor 0 5,
  Gate.xor 3 9,
  Gate.xor 6 10,
  Gate.xor 7 10,
  Gate.xor 1 12,
  Gate.xor 9 13,
  Gate.xor 0 11,
  Gate.xor 14 15,
  Gate.xor 5 11,
  Gate.and 11 16,
  Gate.and 12 14,
  Gate.and 10 13,
  Gate.and 8 15,
  Gate.and 6 17,
  Gate.and 7 9,
  Gate.xor 0 4,
  Gate.xor 1 17,
  Gate.xor 2 15,
  Gate.xor 12 22,
  Gate.xor 1 3,
  Gate.xor 19 24,
  Gate.xor 22 29,
  Gate.xor 1 30,
  Gate.xor 0 30,
  Gate.xor 23 27,
  Gate.xor 29 33,
  Gate.xor 20 33,
  Gate.xor 7 35,
  Gate.xor 3 21,
  Gate.xor 34 37,
  Gate.xor 23 37,
  Gate.xor 5 18,
  Gate.xor 28 36,
  Gate.xor 6 41,
  Gate.xor 12 40,
  Gate.xor 20 43,
  Gate.xor 22 37,
  Gate.xor 44 45,
  Gate.and 24 34,
  Gate.and 44 25,
  Gate.and 46 26,
  Gate.and 42 8,
  Gate.and 38 14,
  Gate.and 39 27,
  Gate.and 31 28,
  Gate.and 32 16,
  Gate.and 36 15,
  Gate.xor 36 51,
  Gate.xor 45 55,
  Gate.xor 56 57,
  Gate.xor 26 19,
  Gate.xor 59 20,
  Gate.xor 60 21,
  Gate.xor 61 47,
  Gate.xor 40 4,
  Gate.xor 62 48,
  Gate.xor 63 22,
  Gate.xor 58 29,
  Gate.xor 64 49,
  Gate.xor 61 65,
  Gate.xor 67 68,
  Gate.xor 50 69,
  Gate.xor 38 64,
  Gate.xor 14 71,
  Gate.xor 70 72,
  Gate.xor 54 67,
  Gate.xor 52 74,
  Gate.xor 55 75,
  Gate.xor 66 5,
  Gate.xor 48 53,
  Gate.xor 54 78,
  Gate.xor 77 79,
  Gate.xor 7 79,
  Gate.xor 52 81,
  Gate.xor 50 82
  ],
  outputs := #[76, 73, 70, 80, 58, 83]
}

def gf64X13_15_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 2,
  Gate.xor 5 6,
  Gate.xor 0 7,
  Gate.xor 4 8,
  Gate.xor 3 7,
  Gate.xor 6 9,
  Gate.xor 4 6,
  Gate.xor 1 12,
  Gate.xor 10 13,
  Gate.xor 3 14,
  Gate.xor 3 13,
  Gate.and 9 3,
  Gate.and 4 7,
  Gate.and 6 14,
  Gate.and 8 10,
  Gate.and 11 15,
  Gate.and 12 16,
  Gate.xor 2 16,
  Gate.xor 0 5,
  Gate.xor 0 11,
  Gate.xor 5 21,
  Gate.xor 1 26,
  Gate.xor 18 26,
  Gate.xor 22 28,
  Gate.xor 14 28,
  Gate.xor 5 20,
  Gate.xor 13 31,
  Gate.xor 29 32,
  Gate.xor 22 32,
  Gate.xor 8 30,
  Gate.xor 13 35,
  Gate.xor 18 31,
  Gate.xor 19 37,
  Gate.xor 33 38,
  Gate.xor 0 39,
  Gate.xor 17 35,
  Gate.xor 19 41,
  Gate.xor 28 42,
  Gate.xor 37 42,
  Gate.xor 6 44,
  Gate.and 1 29,
  Gate.and 43 23,
  Gate.and 45 24,
  Gate.and 40 8,
  Gate.and 33 7,
  Gate.and 34 27,
  Gate.and 30 25,
  Gate.and 36 3,
  Gate.and 39 10,
  Gate.xor 41 23,
  Gate.xor 15 17,
  Gate.xor 55 46,
  Gate.xor 55 19,
  Gate.xor 33 18,
  Gate.xor 9 38,
  Gate.xor 56 18,
  Gate.xor 11 46,
  Gate.xor 58 20,
  Gate.xor 47 63,
  Gate.xor 54 64,
  Gate.xor 52 65,
  Gate.xor 59 46,
  Gate.xor 48 49,
  Gate.xor 47 67,
  Gate.xor 68 69,
  Gate.xor 60 46,
  Gate.xor 47 48,
  Gate.xor 51 72,
  Gate.xor 71 73,
  Gate.xor 54 73,
  Gate.xor 53 57,
  Gate.xor 75 76,
  Gate.xor 61 19,
  Gate.xor 46 50,
  Gate.xor 52 79,
  Gate.xor 78 80,
  Gate.xor 62 49,
  Gate.xor 51 82,
  Gate.xor 52 53,
  Gate.xor 83 84
  ],
  outputs := #[66, 70, 74, 81, 77, 85]
}

def gf64X19_15_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 2,
  Gate.xor 5 6,
  Gate.xor 0 7,
  Gate.xor 4 8,
  Gate.xor 3 7,
  Gate.xor 6 9,
  Gate.xor 4 6,
  Gate.xor 2 4,
  Gate.xor 10 13,
  Gate.xor 3 14,
  Gate.xor 3 13,
  Gate.and 9 3,
  Gate.and 4 7,
  Gate.and 6 14,
  Gate.and 8 10,
  Gate.and 11 15,
  Gate.and 12 16,
  Gate.xor 2 16,
  Gate.xor 0 5,
  Gate.xor 0 11,
  Gate.xor 5 21,
  Gate.xor 1 26,
  Gate.xor 18 26,
  Gate.xor 22 28,
  Gate.xor 14 28,
  Gate.xor 5 20,
  Gate.xor 13 22,
  Gate.xor 31 32,
  Gate.xor 28 33,
  Gate.xor 19 32,
  Gate.xor 26 35,
  Gate.xor 0 36,
  Gate.xor 1 11,
  Gate.xor 30 38,
  Gate.xor 8 19,
  Gate.xor 17 40,
  Gate.xor 14 41,
  Gate.xor 2 31,
  Gate.xor 27 43,
  Gate.xor 42 44,
  Gate.and 1 29,
  Gate.and 42 23,
  Gate.and 45 24,
  Gate.and 37 8,
  Gate.and 34 7,
  Gate.and 33 27,
  Gate.and 30 25,
  Gate.and 39 3,
  Gate.and 36 10,
  Gate.xor 8 1,
  Gate.xor 55 18,
  Gate.xor 56 22,
  Gate.xor 0 1,
  Gate.xor 57 46,
  Gate.xor 41 56,
  Gate.xor 58 22,
  Gate.xor 59 47,
  Gate.xor 60 0,
  Gate.xor 61 48,
  Gate.xor 50 54,
  Gate.xor 48 62,
  Gate.xor 49 64,
  Gate.xor 65 67,
  Gate.xor 51 66,
  Gate.xor 65 69,
  Gate.xor 63 49,
  Gate.xor 50 51,
  Gate.xor 53 71,
  Gate.xor 72 73,
  Gate.xor 69 74,
  Gate.xor 44 75,
  Gate.xor 36 76,
  Gate.xor 60 25,
  Gate.xor 46 50,
  Gate.xor 52 78,
  Gate.xor 79 80,
  Gate.xor 71 17,
  Gate.xor 21 82,
  Gate.xor 51 83,
  Gate.xor 22 84
  ],
  outputs := #[68, 70, 74, 81, 85, 77]
}

theorem q2263_inv_acyclic   : isAcyclic q2263Inv_15_AD2 = true := by decide
theorem q2263_inv_and_count : countAnd q2263Inv_15_AD2 = 15 := by decide
theorem q2263_inv_not_count : countNot q2263Inv_15_AD2 = 0 := by decide
theorem q2263_inv_total     : q2263Inv_15_AD2.gates.size = 78 := by decide
theorem q2263_inv_and_depth : andDepth q2263Inv_15_AD2 = 2 := by decide
theorem q2263_inv_correct   : matchesTable q2263Inv_15_AD2 q2263InvTable = true := by decide
theorem q2263_inv_bijective : isBijective6 q2263InvTable = true := by decide

theorem x13_acyclic   : isAcyclic gf64X13_15_AD2 = true := by decide
theorem x13_and_count : countAnd gf64X13_15_AD2 = 15 := by decide
theorem x13_not_count : countNot gf64X13_15_AD2 = 0 := by decide
theorem x13_total     : gf64X13_15_AD2.gates.size = 80 := by decide
theorem x13_and_depth : andDepth gf64X13_15_AD2 = 2 := by decide
theorem x13_correct   : matchesTable gf64X13_15_AD2 gf64X13Table = true := by decide
theorem x13_bijective : isBijective6 gf64X13Table = true := by decide

theorem x19_acyclic   : isAcyclic gf64X19_15_AD2 = true := by decide
theorem x19_and_count : countAnd gf64X19_15_AD2 = 15 := by decide
theorem x19_not_count : countNot gf64X19_15_AD2 = 0 := by decide
theorem x19_total     : gf64X19_15_AD2.gates.size = 80 := by decide
theorem x19_and_depth : andDepth gf64X19_15_AD2 = 2 := by decide
theorem x19_correct   : matchesTable gf64X19_15_AD2 gf64X19Table = true := by decide
theorem x19_bijective : isBijective6 gf64X19Table = true := by decide
