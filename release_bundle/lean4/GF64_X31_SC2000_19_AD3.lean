-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- ALL-TIME WORLD RECORDS AT AND-DEPTH = 3 (19 AND gates, 0 NOT gates):
--   1. GF(2^6) Inverse X^62 (mod x^6+x+1): 19 AND + 81 XOR + 0 XNOR + 0 NOT = 100 total, AD=3
--   2. GF(2^6) Power Map X^31:             19 AND + 82 XOR + 0 XNOR + 0 NOT = 101 total, AD=3 (beats TCHES 2026 Table 5: 21 AND, AD=3!)
--   3. Official SC2000-6 S-box:            19 AND + 79 XOR + 5 XNOR + 0 NOT = 103 total, AD=3 (beats TCHES 2026 Table 5 [FWZ+24]: 19 AND, AD=7!)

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

def gf64X62Table : Array Nat := #[0, 1, 33, 62, 49, 43, 31, 44, 57, 37, 52, 28, 46, 40, 22, 25, 61, 54, 51, 39, 26, 35, 14, 24, 23, 15, 20, 34, 11, 53, 45, 6, 63, 2, 27, 21, 56, 9, 50, 19, 13, 47, 48, 5, 7, 30, 12, 41, 42, 4, 38, 18, 10, 29, 17, 60, 36, 8, 59, 58, 55, 16, 3, 32]
def gf64X31Table : Array Nat := #[0, 1, 37, 57, 33, 62, 28, 52, 51, 39, 34, 20, 61, 54, 15, 23, 49, 43, 40, 46, 31, 44, 25, 22, 14, 24, 6, 45, 26, 35, 53, 11, 56, 9, 30, 7, 50, 19, 41, 12, 17, 60, 32, 3, 10, 29, 16, 55, 63, 2, 47, 13, 27, 21, 5, 48, 38, 18, 58, 59, 42, 4, 8, 36]
def sc2000Table  : Array Nat := #[47, 59, 25, 42, 15, 23, 28, 39, 26, 38, 36, 19, 60, 24, 29, 56, 37, 63, 20, 61, 55, 2, 30, 44, 9, 10, 6, 22, 53, 48, 51, 11, 62, 52, 35, 18, 14, 46, 0, 54, 17, 40, 27, 4, 31, 8, 5, 12, 3, 16, 41, 34, 33, 7, 45, 49, 50, 58, 1, 21, 43, 57, 32, 13]

def gf64X62_19_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 0 3,
  Gate.xor 0 5,
  Gate.xor 1 7,
  Gate.xor 4 8,
  Gate.xor 6 9,
  Gate.xor 2 7,
  Gate.xor 5 10,
  Gate.xor 8 12,
  Gate.xor 2 13,
  Gate.xor 6 14,
  Gate.xor 1 5,
  Gate.xor 2 6,
  Gate.xor 16 17,
  Gate.and 14 0,
  Gate.and 18 8,
  Gate.and 9 13,
  Gate.and 10 15,
  Gate.and 11 4,
  Gate.and 12 2,
  Gate.and 6 8,
  Gate.xor 21 24,
  Gate.xor 1 25,
  Gate.xor 26 27,
  Gate.xor 0 19,
  Gate.xor 28 29,
  Gate.xor 21 22,
  Gate.xor 17 31,
  Gate.xor 19 20,
  Gate.xor 32 33,
  Gate.xor 23 28,
  Gate.xor 15 20,
  Gate.xor 35 36,
  Gate.and 37 34,
  Gate.and 37 30,
  Gate.and 34 30,
  Gate.xor 13 38,
  Gate.xor 8 38,
  Gate.xor 0 17,
  Gate.xor 5 42,
  Gate.xor 22 24,
  Gate.xor 39 40,
  Gate.xor 15 46,
  Gate.xor 10 46,
  Gate.xor 17 48,
  Gate.xor 0 48,
  Gate.xor 20 45,
  Gate.xor 25 39,
  Gate.xor 3 38,
  Gate.xor 48 53,
  Gate.xor 4 52,
  Gate.xor 51 55,
  Gate.xor 15 56,
  Gate.xor 53 56,
  Gate.xor 14 58,
  Gate.xor 3 56,
  Gate.xor 40 51,
  Gate.xor 27 61,
  Gate.xor 41 62,
  Gate.xor 17 62,
  Gate.xor 14 62,
  Gate.and 47 41,
  Gate.and 63 64,
  Gate.and 57 54,
  Gate.and 49 42,
  Gate.and 43 59,
  Gate.and 58 11,
  Gate.and 60 13,
  Gate.and 44 65,
  Gate.and 50 48,
  Gate.xor 23 71,
  Gate.xor 31 72,
  Gate.xor 45 74,
  Gate.xor 40 75,
  Gate.xor 68 77,
  Gate.xor 68 73,
  Gate.xor 25 80,
  Gate.xor 78 79,
  Gate.xor 3 81,
  Gate.xor 30 83,
  Gate.xor 4 84,
  Gate.xor 1 73,
  Gate.xor 36 76,
  Gate.xor 39 67,
  Gate.xor 14 86,
  Gate.xor 70 87,
  Gate.xor 69 90,
  Gate.xor 75 91,
  Gate.xor 59 82,
  Gate.xor 72 93,
  Gate.xor 19 94,
  Gate.xor 66 74,
  Gate.xor 50 96,
  Gate.xor 76 97,
  Gate.xor 31 89,
  Gate.xor 67 99,
  Gate.xor 78 100,
  Gate.xor 17 79,
  Gate.xor 88 102,
  Gate.xor 69 103,
  Gate.xor 37 104
  ],
  outputs := #[92, 95, 101, 85, 98, 105]
}

def gf64X31_19_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 0 3,
  Gate.xor 1 5,
  Gate.xor 0 7,
  Gate.xor 4 8,
  Gate.xor 6 9,
  Gate.xor 5 10,
  Gate.xor 8 11,
  Gate.xor 2 12,
  Gate.xor 6 13,
  Gate.xor 2 5,
  Gate.xor 0 15,
  Gate.xor 2 6,
  Gate.xor 7 17,
  Gate.and 13 0,
  Gate.and 18 8,
  Gate.and 9 12,
  Gate.and 10 14,
  Gate.and 16 4,
  Gate.and 11 2,
  Gate.and 6 8,
  Gate.xor 1 25,
  Gate.xor 21 24,
  Gate.xor 26 27,
  Gate.xor 0 28,
  Gate.xor 19 29,
  Gate.xor 14 28,
  Gate.xor 20 31,
  Gate.xor 23 32,
  Gate.xor 20 22,
  Gate.xor 17 21,
  Gate.xor 34 35,
  Gate.xor 19 36,
  Gate.and 33 37,
  Gate.and 33 30,
  Gate.and 37 30,
  Gate.xor 12 38,
  Gate.xor 8 38,
  Gate.xor 0 17,
  Gate.xor 5 42,
  Gate.xor 39 40,
  Gate.xor 14 45,
  Gate.xor 10 45,
  Gate.xor 17 47,
  Gate.xor 0 47,
  Gate.xor 24 25,
  Gate.xor 34 50,
  Gate.xor 39 51,
  Gate.xor 15 52,
  Gate.xor 3 52,
  Gate.xor 4 54,
  Gate.xor 38 55,
  Gate.xor 13 56,
  Gate.xor 48 54,
  Gate.xor 36 40,
  Gate.xor 28 59,
  Gate.xor 3 38,
  Gate.xor 47 61,
  Gate.xor 51 61,
  Gate.xor 40 63,
  Gate.xor 9 64,
  Gate.and 46 41,
  Gate.and 65 60,
  Gate.and 53 62,
  Gate.and 48 42,
  Gate.and 43 57,
  Gate.and 56 16,
  Gate.and 55 12,
  Gate.and 44 58,
  Gate.and 49 47,
  Gate.xor 24 68,
  Gate.xor 22 75,
  Gate.xor 23 40,
  Gate.xor 74 76,
  Gate.xor 67 77,
  Gate.xor 25 68,
  Gate.xor 19 71,
  Gate.xor 69 78,
  Gate.xor 76 79,
  Gate.xor 81 83,
  Gate.xor 15 84,
  Gate.xor 30 62,
  Gate.xor 33 82,
  Gate.xor 72 77,
  Gate.xor 39 67,
  Gate.xor 17 89,
  Gate.xor 87 90,
  Gate.xor 5 70,
  Gate.xor 82 92,
  Gate.xor 86 93,
  Gate.xor 3 4,
  Gate.xor 57 78,
  Gate.xor 88 96,
  Gate.xor 81 97,
  Gate.xor 20 79,
  Gate.xor 30 73,
  Gate.xor 95 100,
  Gate.xor 80 101,
  Gate.xor 69 72,
  Gate.xor 99 103,
  Gate.xor 66 80,
  Gate.xor 104 105
  ],
  outputs := #[94, 85, 106, 98, 102, 91]
}

def sc2000_19_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 0 3,
  Gate.xor 1 5,
  Gate.xor 0 7,
  Gate.xor 4 8,
  Gate.xor 6 9,
  Gate.xor 5 10,
  Gate.xor 8 11,
  Gate.xor 2 12,
  Gate.xor 6 13,
  Gate.xor 2 5,
  Gate.xor 0 15,
  Gate.xor 2 6,
  Gate.xor 7 17,
  Gate.and 13 0,
  Gate.and 18 8,
  Gate.and 9 12,
  Gate.and 10 14,
  Gate.and 16 4,
  Gate.and 11 2,
  Gate.and 6 8,
  Gate.xor 19 21,
  Gate.xor 1 24,
  Gate.xor 25 27,
  Gate.xor 26 28,
  Gate.xor 0 29,
  Gate.xor 20 28,
  Gate.xor 21 23,
  Gate.xor 14 32,
  Gate.xor 31 33,
  Gate.xor 17 20,
  Gate.xor 26 35,
  Gate.xor 22 36,
  Gate.and 34 37,
  Gate.and 34 30,
  Gate.and 37 30,
  Gate.xor 12 38,
  Gate.xor 8 38,
  Gate.xor 0 17,
  Gate.xor 5 42,
  Gate.xor 22 31,
  Gate.xor 39 40,
  Gate.xor 14 46,
  Gate.xor 10 46,
  Gate.xor 17 48,
  Gate.xor 0 48,
  Gate.xor 40 45,
  Gate.xor 41 51,
  Gate.xor 17 51,
  Gate.xor 13 51,
  Gate.xor 39 45,
  Gate.xor 11 55,
  Gate.xor 38 56,
  Gate.xor 13 57,
  Gate.xor 1 55,
  Gate.xor 15 59,
  Gate.xor 4 46,
  Gate.xor 7 38,
  Gate.xor 61 62,
  Gate.and 47 41,
  Gate.and 52 53,
  Gate.and 60 63,
  Gate.and 49 42,
  Gate.and 43 58,
  Gate.and 57 16,
  Gate.and 56 12,
  Gate.and 44 54,
  Gate.and 50 48,
  Gate.xor 66 72,
  Gate.xor 64 67,
  Gate.xor 25 73,
  Gate.xor 65 70,
  Gate.xor 71 75,
  Gate.xor 23 38,
  Gate.xor 5 74,
  Gate.xor 20 69,
  Gate.xor 72 79,
  Gate.xor 58 76,
  Gate.xor 15 72,
  Gate.xor 75 79,
  Gate.xor 26 78,
  Gate.xor 68 76,
  Gate.xor 2 67,
  Gate.xor 80 87,
  Gate.xor 46 77,
  Gate.xor 53 74,
  Gate.xor 48 85,
  Gate.xor 29 57,
  Gate.xor 76 77,
  Gate.xor 81 91,
  Gate.xor 22 94,
  Gate.xor 55 68,
  Gate.xor 78 90,
  Gate.xor 6 19,
  Gate.xor 84 98,
  Gate.xor 65 96,
  Gate.xor 80 86,
  Gate.xor 0 101,
  Gate.xor 97 102,
  Gate.xnor 82 83,
  Gate.xnor 71 95,
  Gate.xnor 99 100,
  Gate.xnor 92 93,
  Gate.xnor 88 89
  ],
  outputs := #[104, 105, 106, 107, 103, 108]
}

def matchesTable (c : Circuit6) (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun x => evalCircuit6 c x == tbl.getD x 999)

def isBijective6 (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun y => (List.range 64).any (fun x => tbl.getD x 999 == y))

theorem gf64_x62_acyclic   : isAcyclic gf64X62_19_AD3 = true := by decide
theorem gf64_x62_and_count : countAnd gf64X62_19_AD3 = 19 := by decide
theorem gf64_x62_not_count : countNot gf64X62_19_AD3 = 0 := by decide
theorem gf64_x62_total     : gf64X62_19_AD3.gates.size = 100 := by decide
theorem gf64_x62_and_depth : andDepth gf64X62_19_AD3 = 3 := by decide
theorem gf64_x62_correct   : matchesTable gf64X62_19_AD3 gf64X62Table = true := by decide

theorem gf64_x31_acyclic   : isAcyclic gf64X31_19_AD3 = true := by decide
theorem gf64_x31_and_count : countAnd gf64X31_19_AD3 = 19 := by decide
theorem gf64_x31_not_count : countNot gf64X31_19_AD3 = 0 := by decide
theorem gf64_x31_total     : gf64X31_19_AD3.gates.size = 101 := by decide
theorem gf64_x31_and_depth : andDepth gf64X31_19_AD3 = 3 := by decide
theorem gf64_x31_correct   : matchesTable gf64X31_19_AD3 gf64X31Table = true := by decide
theorem gf64_x31_bijective : isBijective6 gf64X31Table = true := by decide

theorem sc2000_acyclic     : isAcyclic sc2000_19_AD3 = true := by decide
theorem sc2000_and_count   : countAnd sc2000_19_AD3 = 19 := by decide
theorem sc2000_not_count   : countNot sc2000_19_AD3 = 0 := by decide
theorem sc2000_total       : sc2000_19_AD3.gates.size = 103 := by decide
theorem sc2000_and_depth   : andDepth sc2000_19_AD3 = 3 := by decide
theorem sc2000_correct     : matchesTable sc2000_19_AD3 sc2000Table = true := by decide
theorem sc2000_bijective   : isBijective6 sc2000Table = true := by decide
