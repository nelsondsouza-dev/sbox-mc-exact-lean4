-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- BATCH #4B (A100 WAVE-2C RECORDS):
--   1. Official SPEEDY-6 (CHES 2021, SPEEDY.c, L=24, bij): 16 AND + 57 XOR + 1 XNOR + 0 NOT = 74 total, AD=3, LD=15 (beats BDM 20 AND at AD=3 by -4 ANDs!)
--   2. Q_2262 Inv (TCHES 2026(2) Table 5, Deg 3, bij): 12 AND + 44 XOR + 0 XNOR + 0 NOT = 56 total, AD=2, LD=10 (beats BDM 13 AND at AD=2 by -1 AND!)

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
def q2262InvTable        : Array Nat := #[0, 1, 2, 3, 4, 8, 5, 16, 6, 32, 7, 59, 9, 39, 18, 63, 10, 46, 60, 40, 17, 45, 36, 49, 50, 11, 43, 56, 55, 19, 52, 35, 12, 42, 58, 23, 21, 62, 37, 28, 41, 47, 13, 26, 34, 44, 25, 31, 27, 15, 57, 22, 20, 24, 48, 30, 61, 51, 33, 14, 53, 38, 54, 29]

def speedy6_16_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 2 5,
  Gate.xor 1 3,
  Gate.xor 3 6,
  Gate.xor 4 6,
  Gate.xor 2 7,
  Gate.xor 1 2,
  Gate.xor 1 5,
  Gate.xor 0 12,
  Gate.xor 3 13,
  Gate.xor 3 4,
  Gate.xor 2 15,
  Gate.and 6 7,
  Gate.and 8 4,
  Gate.and 16 9,
  Gate.and 6 5,
  Gate.and 10 11,
  Gate.and 1 12,
  Gate.and 14 13,
  Gate.xor 18 21,
  Gate.xor 1 17,
  Gate.xor 22 25,
  Gate.xor 20 25,
  Gate.xor 18 19,
  Gate.xor 4 28,
  Gate.xor 23 29,
  Gate.xor 2 21,
  Gate.xor 0 31,
  Gate.xor 22 32,
  Gate.xor 6 27,
  Gate.xor 33 34,
  Gate.xor 22 28,
  Gate.xor 2 36,
  Gate.xor 25 35,
  Gate.xor 4 38,
  Gate.and 39 24,
  Gate.and 22 35,
  Gate.and 32 26,
  Gate.and 5 30,
  Gate.and 37 5,
  Gate.and 17 27,
  Gate.xor 20 44,
  Gate.xor 3 22,
  Gate.xor 7 43,
  Gate.xor 14 48,
  Gate.xor 20 49,
  Gate.xor 21 40,
  Gate.xor 50 51,
  Gate.xor 8 19,
  Gate.xor 53 20,
  Gate.xor 22 54,
  Gate.xor 23 41,
  Gate.xor 55 56,
  Gate.and 0 52,
  Gate.and 46 49,
  Gate.and 57 47,
  Gate.xor 42 44,
  Gate.xor 28 61,
  Gate.xor 31 35,
  Gate.xor 58 61,
  Gate.xor 63 64,
  Gate.xor 14 37,
  Gate.xor 4 66,
  Gate.xor 50 67,
  Gate.xor 47 0,
  Gate.xor 69 20,
  Gate.xor 70 23,
  Gate.xor 45 71,
  Gate.xor 50 72,
  Gate.xor 60 72,
  Gate.xor 59 74,
  Gate.xor 16 57,
  Gate.xor 74 76,
  Gate.xor 39 77,
  Gate.xnor 3 73
  ],
  outputs := #[75, 78, 68, 79, 62, 65]
}

def q2262Inv_12_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 3 4,
  Gate.xor 0 3,
  Gate.xor 2 7,
  Gate.xor 4 5,
  Gate.xor 1 9,
  Gate.xor 0 5,
  Gate.xor 2 11,
  Gate.and 1 5,
  Gate.and 12 10,
  Gate.and 1 6,
  Gate.and 0 8,
  Gate.and 7 6,
  Gate.and 0 10,
  Gate.xor 3 11,
  Gate.xor 12 15,
  Gate.xor 0 20,
  Gate.xor 8 20,
  Gate.xor 10 20,
  Gate.xor 13 17,
  Gate.xor 4 24,
  Gate.xor 19 25,
  Gate.xor 14 16,
  Gate.xor 9 27,
  Gate.xor 4 28,
  Gate.xor 0 24,
  Gate.xor 18 30,
  Gate.xor 4 18,
  Gate.xor 1 32,
  Gate.xor 8 33,
  Gate.and 21 26,
  Gate.and 34 28,
  Gate.and 29 19,
  Gate.and 19 22,
  Gate.and 31 19,
  Gate.and 23 25,
  Gate.xor 16 32,
  Gate.xor 36 41,
  Gate.xor 2 35,
  Gate.xor 17 43,
  Gate.xor 25 27,
  Gate.xor 45 15,
  Gate.xor 46 18,
  Gate.xor 47 35,
  Gate.xor 39 40,
  Gate.xor 48 49,
  Gate.xor 37 50,
  Gate.xor 24 33,
  Gate.xor 50 52,
  Gate.xor 19 17,
  Gate.xor 37 54,
  Gate.xor 18 55,
  Gate.xor 40 56,
  Gate.xor 11 15,
  Gate.xor 38 39,
  Gate.xor 58 59,
  Gate.xor 18 60
  ],
  outputs := #[51, 53, 44, 57, 42, 61]
}

theorem speedy6_16_acyclic   : isAcyclic speedy6_16_AD3 = true := by decide
theorem speedy6_16_and_count : countAnd speedy6_16_AD3 = 16 := by decide
theorem speedy6_16_not_count : countNot speedy6_16_AD3 = 0 := by decide
theorem speedy6_16_total     : speedy6_16_AD3.gates.size = 74 := by decide
theorem speedy6_16_and_depth : andDepth speedy6_16_AD3 = 3 := by decide
theorem speedy6_16_correct   : matchesTable speedy6_16_AD3 speedy6OfficialTable = true := by decide
theorem speedy6_16_bijective : isBijective6 speedy6OfficialTable = true := by decide

theorem q2262_inv_acyclic   : isAcyclic q2262Inv_12_AD2 = true := by decide
theorem q2262_inv_and_count : countAnd q2262Inv_12_AD2 = 12 := by decide
theorem q2262_inv_not_count : countNot q2262Inv_12_AD2 = 0 := by decide
theorem q2262_inv_total     : q2262Inv_12_AD2.gates.size = 56 := by decide
theorem q2262_inv_and_depth : andDepth q2262Inv_12_AD2 = 2 := by decide
theorem q2262_inv_correct   : matchesTable q2262Inv_12_AD2 q2262InvTable = true := by decide
theorem q2262_inv_bijective : isBijective6 q2262InvTable = true := by decide
