-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- BATCH #6 (WAVE-3 SPEEDY SWEEP + Q_2259 INV + GF(2^6) X^21):
--   1. Official SPEEDY-6 (CHES 2021, SPEEDY.c, L=24, bij): 15 AND + 61 XOR + 1 XNOR + 0 NOT = 77 total, AD=3 ([6,6,3]), LD=15 (-5 ANDs / -25% vs BDM 20!)
--   2. SPEEDY_BDM (TCHES 2026(2) Table 5 / L254 L=28 LUT, bij): 17 AND + 63 XOR + 1 XNOR + 0 NOT = 81 total, AD=3 ([7,7,3]), LD=13 (-3 ANDs apples-to-apples vs BDM 20!)
--   3. Q_2259 Inv (TCHES 2026(2) Table 5, Deg 3, bij): 12 AND + 49 XOR + 0 NOT = 61 total, AD=2 ([6,6]), LD=15 (-1 AND vs BDM 13; 6th Q_* Inv broken!)
--   4. GF(2^6) X^21 (0x5b, implem-sbox L212, Deg 3): 7 AND + 30 XOR + 0 NOT = 37 total, AD=2 ([3,4]), LD=14 (-3 ANDs vs L212 10!)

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

def speedy6OfficialTable : Array Nat := #[8, 0, 9, 3, 56, 16, 41, 19, 12, 13, 4, 7, 48, 1, 32, 35, 26, 18, 24, 50, 62, 22, 44, 54, 28, 29, 20, 55, 52, 5, 36, 39, 2, 6, 11, 15, 51, 23, 33, 21, 10, 27, 14, 31, 49, 17, 37, 53, 34, 38, 42, 46, 58, 30, 40, 60, 43, 59, 47, 63, 57, 25, 45, 61]
def speedyBdmTable       : Array Nat := #[8, 0, 9, 3, 56, 16, 41, 19, 12, 13, 4, 7, 48, 1, 32, 35, 26, 18, 24, 50, 62, 22, 44, 54, 28, 29, 20, 55, 52, 5, 36, 39, 2, 6, 11, 15, 51, 23, 33, 21, 10, 27, 31, 14, 49, 17, 37, 53, 34, 38, 42, 46, 58, 30, 40, 60, 43, 59, 47, 63, 57, 25, 45, 61]
def q2259InvTable        : Array Nat := #[0, 1, 2, 3, 4, 8, 5, 16, 6, 26, 7, 9, 32, 35, 30, 22, 10, 31, 59, 55, 17, 27, 60, 54, 34, 33, 58, 50, 51, 61, 11, 23, 12, 52, 36, 48, 49, 53, 29, 44, 40, 18, 46, 42, 25, 13, 39, 20, 24, 43, 41, 47, 37, 56, 15, 62, 38, 28, 19, 14, 63, 57, 45, 21]
def gf64X21Table         : Array Nat := #[0, 1, 14, 15, 15, 14, 1, 15, 1, 14, 15, 15, 14, 14, 1, 1, 14, 15, 15, 14, 1, 14, 1, 1, 15, 14, 15, 1, 14, 14, 14, 14, 15, 1, 1, 1, 1, 14, 15, 1, 14, 1, 15, 1, 14, 15, 14, 1, 1, 14, 15, 14, 1, 1, 14, 15, 15, 15, 15, 14, 15, 15, 15, 1]

def speedy6_15_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 2 5,
  Gate.xor 1 3,
  Gate.xor 3 6,
  Gate.xor 4 6,
  Gate.xor 2 8,
  Gate.xor 9 10,
  Gate.xor 1 5,
  Gate.xor 0 12,
  Gate.xor 3 13,
  Gate.and 6 7,
  Gate.and 8 4,
  Gate.and 11 9,
  Gate.and 6 10,
  Gate.and 12 1,
  Gate.and 14 13,
  Gate.xor 1 2,
  Gate.xor 0 21,
  Gate.xor 1 16,
  Gate.xor 1 18,
  Gate.xor 6 24,
  Gate.xor 19 24,
  Gate.xor 12 19,
  Gate.xor 15 27,
  Gate.xor 22 27,
  Gate.xor 20 28,
  Gate.xor 0 4,
  Gate.xor 30 31,
  Gate.xor 9 17,
  Gate.xor 15 31,
  Gate.xor 33 34,
  Gate.xor 23 35,
  Gate.xor 16 33,
  Gate.xor 20 37,
  Gate.and 25 21,
  Gate.and 38 26,
  Gate.and 22 28,
  Gate.and 5 32,
  Gate.and 5 36,
  Gate.and 23 29,
  Gate.xor 17 42,
  Gate.xor 3 19,
  Gate.xor 29 30,
  Gate.xor 8 35,
  Gate.xor 16 19,
  Gate.xor 42 49,
  Gate.xor 19 39,
  Gate.xor 48 51,
  Gate.xor 1 44,
  Gate.xor 47 53,
  Gate.xor 34 5,
  Gate.xor 40 42,
  Gate.xor 44 56,
  Gate.xor 55 57,
  Gate.and 58 54,
  Gate.and 45 50,
  Gate.and 46 52,
  Gate.xor 7 43,
  Gate.xor 33 62,
  Gate.xor 50 63,
  Gate.xor 5 60,
  Gate.xor 39 47,
  Gate.xor 65 66,
  Gate.xor 32 57,
  Gate.xor 35 46,
  Gate.xor 20 69,
  Gate.xor 42 52,
  Gate.xor 43 70,
  Gate.xor 61 70,
  Gate.xor 18 73,
  Gate.xor 36 0,
  Gate.xor 41 75,
  Gate.xor 25 76,
  Gate.xor 39 43,
  Gate.xor 76 78,
  Gate.xor 59 77,
  Gate.xor 68 80,
  Gate.xnor 71 72
  ],
  outputs := #[67, 74, 64, 82, 79, 81]
}

def speedyBdm_17_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 2 5,
  Gate.xor 1 3,
  Gate.xor 3 6,
  Gate.xor 4 6,
  Gate.xor 1 2,
  Gate.xor 2 7,
  Gate.xor 1 5,
  Gate.xor 0 12,
  Gate.xor 3 13,
  Gate.xor 7 9,
  Gate.xor 12 15,
  Gate.and 6 7,
  Gate.and 8 4,
  Gate.and 16 9,
  Gate.and 5 6,
  Gate.and 10 11,
  Gate.and 12 1,
  Gate.and 13 14,
  Gate.xor 13 20,
  Gate.xor 6 19,
  Gate.xor 18 21,
  Gate.xor 7 22,
  Gate.xor 17 20,
  Gate.xor 21 28,
  Gate.xor 10 28,
  Gate.xor 2 22,
  Gate.xor 17 31,
  Gate.xor 10 32,
  Gate.xor 3 22,
  Gate.xor 0 34,
  Gate.xor 4 19,
  Gate.xor 17 36,
  Gate.xor 18 31,
  Gate.xor 19 38,
  Gate.xor 22 23,
  Gate.xor 4 40,
  Gate.and 41 5,
  Gate.and 22 35,
  Gate.and 24 33,
  Gate.and 39 5,
  Gate.and 25 26,
  Gate.and 29 27,
  Gate.and 30 37,
  Gate.xor 0 47,
  Gate.xor 20 45,
  Gate.xor 3 29,
  Gate.xor 14 39,
  Gate.xor 27 52,
  Gate.xor 41 53,
  Gate.xor 49 42,
  Gate.xor 45 46,
  Gate.xor 38 47,
  Gate.xor 12 56,
  Gate.xor 57 58,
  Gate.xor 48 55,
  Gate.xor 56 60,
  Gate.and 61 49,
  Gate.and 50 54,
  Gate.and 51 59,
  Gate.xor 0 50,
  Gate.xor 25 46,
  Gate.xor 44 66,
  Gate.xor 64 67,
  Gate.xor 55 65,
  Gate.xor 24 57,
  Gate.xor 23 63,
  Gate.xor 70 71,
  Gate.xor 64 72,
  Gate.xor 56 5,
  Gate.xor 21 43,
  Gate.xor 19 75,
  Gate.xor 74 76,
  Gate.xor 52 0,
  Gate.xor 4 42,
  Gate.xor 45 79,
  Gate.xor 78 80,
  Gate.xor 65 6,
  Gate.xor 44 82,
  Gate.xor 62 83,
  Gate.xor 17 84,
  Gate.xnor 40 69
  ],
  outputs := #[73, 77, 81, 86, 68, 85]
}

def q2259Inv_12_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 2 5,
  Gate.xor 1 6,
  Gate.xor 0 3,
  Gate.xor 1 2,
  Gate.xor 1 4,
  Gate.xor 3 10,
  Gate.xor 5 11,
  Gate.xor 8 12,
  Gate.xor 7 13,
  Gate.xor 5 14,
  Gate.and 5 12,
  Gate.and 6 14,
  Gate.and 15 7,
  Gate.and 11 8,
  Gate.and 6 11,
  Gate.and 9 11,
  Gate.xor 15 20,
  Gate.xor 6 22,
  Gate.xor 16 21,
  Gate.xor 0 23,
  Gate.xor 18 25,
  Gate.xor 16 26,
  Gate.xor 1 19,
  Gate.xor 13 28,
  Gate.xor 11 24,
  Gate.xor 1 30,
  Gate.xor 29 30,
  Gate.xor 26 30,
  Gate.xor 0 17,
  Gate.xor 28 34,
  Gate.xor 16 34,
  Gate.xor 16 32,
  Gate.xor 7 37,
  Gate.and 38 35,
  Gate.and 23 31,
  Gate.and 36 22,
  Gate.and 27 29,
  Gate.and 32 24,
  Gate.and 33 26,
  Gate.xor 16 44,
  Gate.xor 18 45,
  Gate.xor 18 43,
  Gate.xor 21 47,
  Gate.xor 28 48,
  Gate.xor 3 48,
  Gate.xor 42 45,
  Gate.xor 50 51,
  Gate.xor 48 6,
  Gate.xor 13 47,
  Gate.xor 53 0,
  Gate.xor 16 41,
  Gate.xor 39 56,
  Gate.xor 55 57,
  Gate.xor 54 1,
  Gate.xor 40 59,
  Gate.xor 41 60,
  Gate.xor 42 61,
  Gate.xor 27 9,
  Gate.xor 34 42,
  Gate.xor 39 64,
  Gate.xor 63 65
  ],
  outputs := #[58, 52, 49, 62, 66, 46]
}

def gf64X21_7_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 2 4,
  Gate.xor 0 5,
  Gate.xor 6 7,
  Gate.xor 3 4,
  Gate.xor 5 9,
  Gate.xor 8 9,
  Gate.xor 0 9,
  Gate.and 6 0,
  Gate.and 8 11,
  Gate.and 10 12,
  Gate.xor 0 3,
  Gate.xor 0 11,
  Gate.xor 1 17,
  Gate.xor 3 18,
  Gate.xor 1 14,
  Gate.xor 9 20,
  Gate.xor 13 21,
  Gate.xor 3 20,
  Gate.xor 15 23,
  Gate.xor 0 6,
  Gate.xor 14 25,
  Gate.xor 0 13,
  Gate.xor 15 27,
  Gate.and 24 16,
  Gate.and 26 17,
  Gate.and 18 28,
  Gate.and 22 19,
  Gate.xor 13 29,
  Gate.xor 20 33,
  Gate.xor 15 34,
  Gate.xor 31 35,
  Gate.xor 1 33,
  Gate.xor 3 37,
  Gate.xor 5 38,
  Gate.xor 39 30,
  Gate.xor 32 40,
  Gate.xor 0 0
  ],
  outputs := #[41, 36, 36, 36, 42, 42]
}

theorem speedy6_15_acyclic   : isAcyclic speedy6_15_AD3 = true := by decide
theorem speedy6_15_and_count : countAnd speedy6_15_AD3 = 15 := by decide
theorem speedy6_15_not_count : countNot speedy6_15_AD3 = 0 := by decide
theorem speedy6_15_total     : speedy6_15_AD3.gates.size = 77 := by decide
theorem speedy6_15_and_depth : andDepth speedy6_15_AD3 = 3 := by decide
theorem speedy6_15_correct   : matchesTable speedy6_15_AD3 speedy6OfficialTable = true := by decide
theorem speedy6_15_bijective : isBijective6 speedy6OfficialTable = true := by decide

theorem speedy_bdm_17_acyclic   : isAcyclic speedyBdm_17_AD3 = true := by decide
theorem speedy_bdm_17_and_count : countAnd speedyBdm_17_AD3 = 17 := by decide
theorem speedy_bdm_17_not_count : countNot speedyBdm_17_AD3 = 0 := by decide
theorem speedy_bdm_17_total     : speedyBdm_17_AD3.gates.size = 81 := by decide
theorem speedy_bdm_17_and_depth : andDepth speedyBdm_17_AD3 = 3 := by decide
theorem speedy_bdm_17_correct   : matchesTable speedyBdm_17_AD3 speedyBdmTable = true := by decide
theorem speedy_bdm_17_bijective : isBijective6 speedyBdmTable = true := by decide

theorem q2259_inv_acyclic   : isAcyclic q2259Inv_12_AD2 = true := by decide
theorem q2259_inv_and_count : countAnd q2259Inv_12_AD2 = 12 := by decide
theorem q2259_inv_not_count : countNot q2259Inv_12_AD2 = 0 := by decide
theorem q2259_inv_total     : q2259Inv_12_AD2.gates.size = 61 := by decide
theorem q2259_inv_and_depth : andDepth q2259Inv_12_AD2 = 2 := by decide
theorem q2259_inv_correct   : matchesTable q2259Inv_12_AD2 q2259InvTable = true := by decide
theorem q2259_inv_bijective : isBijective6 q2259InvTable = true := by decide

theorem x21_7_acyclic   : isAcyclic gf64X21_7_AD2 = true := by decide
theorem x21_7_and_count : countAnd gf64X21_7_AD2 = 7 := by decide
theorem x21_7_not_count : countNot gf64X21_7_AD2 = 0 := by decide
theorem x21_7_total     : gf64X21_7_AD2.gates.size = 37 := by decide
theorem x21_7_and_depth : andDepth gf64X21_7_AD2 = 2 := by decide
theorem x21_7_correct   : matchesTable gf64X21_7_AD2 gf64X21Table = true := by decide
