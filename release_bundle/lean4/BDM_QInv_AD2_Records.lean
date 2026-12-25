-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- ALL-TIME AD=2 RECORDS BEATING TCHES 2026(2) TABLE 5 (Bolzer-Duval-Minier):
--   1. Q_2258 Inv (deg=3, bij): 10 AND + 37 XOR + 0 NOT = 47 total, AD=2, LD=12 (beats BDM 11 AND / 38 XOR / 49 total)
--   2. Q_2261 Inv (deg=3, bij): 10 AND + 38 XOR + 0 NOT = 48 total, AD=2, LD=12 (beats BDM 11 AND / 43 XOR / 54 total)
--   3. Q_2257 Inv (deg=3, bij): 12 AND + 47 XOR + 0 NOT = 59 total, AD=2, LD=16 (beats BDM 13 AND at AD=2)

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

def q2258InvTable : Array Nat := #[0, 1, 2, 3, 4, 7, 5, 6, 8, 16, 32, 42, 9, 19, 38, 46, 10, 17, 53, 63, 11, 18, 48, 56, 57, 33, 47, 52, 49, 43, 39, 62, 12, 55, 31, 36, 50, 29, 34, 13, 54, 20, 25, 41, 27, 45, 51, 23, 59, 26, 21, 37, 22, 35, 60, 24, 44, 14, 61, 28, 30, 40, 15, 58]
def q2261InvTable : Array Nat := #[0, 1, 2, 3, 4, 8, 5, 16, 6, 32, 7, 9, 38, 20, 62, 61, 10, 22, 25, 28, 34, 18, 43, 27, 30, 44, 60, 63, 41, 46, 11, 36, 12, 37, 17, 56, 42, 54, 52, 49, 45, 35, 51, 21, 47, 13, 40, 59, 19, 31, 39, 50, 33, 57, 15, 23, 24, 58, 29, 14, 53, 26, 48, 55]
def q2257InvTable : Array Nat := #[0, 1, 2, 3, 4, 7, 5, 6, 8, 16, 32, 47, 9, 19, 43, 38, 10, 17, 52, 56, 11, 18, 63, 49, 42, 33, 62, 53, 57, 48, 46, 39, 12, 36, 54, 30, 28, 34, 51, 13, 24, 20, 44, 55, 50, 40, 26, 23, 60, 37, 21, 27, 22, 25, 35, 59, 58, 14, 29, 41, 61, 31, 15, 45]

def q2258Inv_10_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 3,
  Gate.xor 3 4,
  Gate.xor 1 4,
  Gate.xor 2 8,
  Gate.xor 0 4,
  Gate.xor 0 1,
  Gate.xor 2 3,
  Gate.xor 10 12,
  Gate.and 6 7,
  Gate.and 3 9,
  Gate.and 2 8,
  Gate.and 5 13,
  Gate.and 2 10,
  Gate.and 11 12,
  Gate.xor 15 18,
  Gate.xor 4 20,
  Gate.xor 13 21,
  Gate.xor 3 22,
  Gate.xor 5 16,
  Gate.xor 8 24,
  Gate.xor 13 24,
  Gate.xor 5 7,
  Gate.xor 14 27,
  Gate.xor 11 28,
  Gate.xor 12 29,
  Gate.xor 19 27,
  Gate.xor 12 31,
  Gate.and 25 21,
  Gate.and 26 22,
  Gate.and 28 30,
  Gate.and 32 23,
  Gate.xor 3 14,
  Gate.xor 17 37,
  Gate.xor 12 15,
  Gate.xor 33 39,
  Gate.xor 27 40,
  Gate.xor 9 34,
  Gate.xor 23 42,
  Gate.xor 39 43,
  Gate.xor 24 40,
  Gate.xor 18 45,
  Gate.xor 36 46,
  Gate.xor 46 37,
  Gate.xor 19 35,
  Gate.xor 48 49,
  Gate.xor 34 50,
  Gate.xor 39 50
  ],
  outputs := #[51, 44, 41, 47, 52, 38]
}

def q2261Inv_10_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 3,
  Gate.xor 0 6,
  Gate.xor 4 6,
  Gate.xor 0 8,
  Gate.xor 2 9,
  Gate.xor 0 5,
  Gate.xor 3 11,
  Gate.and 10 3,
  Gate.and 2 6,
  Gate.and 4 7,
  Gate.and 8 12,
  Gate.and 2 9,
  Gate.and 0 6,
  Gate.xor 0 2,
  Gate.xor 2 12,
  Gate.xor 7 17,
  Gate.xor 20 21,
  Gate.xor 3 14,
  Gate.xor 15 23,
  Gate.xor 21 24,
  Gate.xor 16 25,
  Gate.xor 18 23,
  Gate.xor 20 27,
  Gate.xor 0 25,
  Gate.xor 4 29,
  Gate.xor 5 27,
  Gate.xor 13 31,
  Gate.and 28 25,
  Gate.and 22 30,
  Gate.and 32 19,
  Gate.and 26 8,
  Gate.xor 15 34,
  Gate.xor 1 37,
  Gate.xor 27 35,
  Gate.xor 37 39,
  Gate.xor 36 40,
  Gate.xor 3 13,
  Gate.xor 36 42,
  Gate.xor 21 43,
  Gate.xor 16 17,
  Gate.xor 2 32,
  Gate.xor 45 46,
  Gate.xor 4 18,
  Gate.xor 33 48,
  Gate.xor 11 49,
  Gate.xor 35 49,
  Gate.xor 26 51,
  Gate.xor 38 52
  ],
  outputs := #[44, 53, 47, 50, 38, 41]
}

def q2257Inv_12_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 0 4,
  Gate.xor 3 4,
  Gate.xor 2 4,
  Gate.xor 5 7,
  Gate.xor 0 2,
  Gate.xor 1 7,
  Gate.xor 8 11,
  Gate.and 6 5,
  Gate.and 5 7,
  Gate.and 5 8,
  Gate.and 2 9,
  Gate.and 7 12,
  Gate.and 10 7,
  Gate.xor 1 4,
  Gate.xor 10 19,
  Gate.xor 3 18,
  Gate.xor 15 21,
  Gate.xor 9 21,
  Gate.xor 16 23,
  Gate.xor 13 16,
  Gate.xor 8 25,
  Gate.xor 5 15,
  Gate.xor 26 27,
  Gate.xor 19 28,
  Gate.xor 14 29,
  Gate.xor 17 28,
  Gate.xor 24 30,
  Gate.xor 5 32,
  Gate.xor 14 21,
  Gate.xor 8 34,
  Gate.xor 24 31,
  Gate.xor 25 36,
  Gate.xor 34 36,
  Gate.xor 20 38,
  Gate.and 24 30,
  Gate.and 19 37,
  Gate.and 33 29,
  Gate.and 22 20,
  Gate.and 26 14,
  Gate.and 39 35,
  Gate.xor 11 40,
  Gate.xor 30 46,
  Gate.xor 35 47,
  Gate.xor 9 13,
  Gate.xor 27 42,
  Gate.xor 43 48,
  Gate.xor 49 51,
  Gate.xor 49 50,
  Gate.xor 11 53,
  Gate.xor 0 13,
  Gate.xor 18 44,
  Gate.xor 46 56,
  Gate.xor 4 36,
  Gate.xor 41 55,
  Gate.xor 56 59,
  Gate.xor 57 58,
  Gate.xor 42 61,
  Gate.xor 45 52,
  Gate.xor 57 63
  ],
  outputs := #[60, 64, 54, 52, 48, 62]
}

def matchesTable (c : Circuit6) (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun x => evalCircuit6 c x == tbl.getD x 999)

def isBijective6 (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun y => (List.range 64).any (fun x => tbl.getD x 999 == y))

theorem q2258_inv_acyclic   : isAcyclic q2258Inv_10_AD2 = true := by decide
theorem q2258_inv_and_count : countAnd q2258Inv_10_AD2 = 10 := by decide
theorem q2258_inv_not_count : countNot q2258Inv_10_AD2 = 0 := by decide
theorem q2258_inv_total     : q2258Inv_10_AD2.gates.size = 47 := by decide
theorem q2258_inv_and_depth : andDepth q2258Inv_10_AD2 = 2 := by decide
theorem q2258_inv_correct   : matchesTable q2258Inv_10_AD2 q2258InvTable = true := by decide
theorem q2258_inv_bijective : isBijective6 q2258InvTable = true := by decide

theorem q2261_inv_acyclic   : isAcyclic q2261Inv_10_AD2 = true := by decide
theorem q2261_inv_and_count : countAnd q2261Inv_10_AD2 = 10 := by decide
theorem q2261_inv_not_count : countNot q2261Inv_10_AD2 = 0 := by decide
theorem q2261_inv_total     : q2261Inv_10_AD2.gates.size = 48 := by decide
theorem q2261_inv_and_depth : andDepth q2261Inv_10_AD2 = 2 := by decide
theorem q2261_inv_correct   : matchesTable q2261Inv_10_AD2 q2261InvTable = true := by decide
theorem q2261_inv_bijective : isBijective6 q2261InvTable = true := by decide

theorem q2257_inv_acyclic   : isAcyclic q2257Inv_12_AD2 = true := by decide
theorem q2257_inv_and_count : countAnd q2257Inv_12_AD2 = 12 := by decide
theorem q2257_inv_not_count : countNot q2257Inv_12_AD2 = 0 := by decide
theorem q2257_inv_total     : q2257Inv_12_AD2.gates.size = 59 := by decide
theorem q2257_inv_and_depth : andDepth q2257Inv_12_AD2 = 2 := by decide
theorem q2257_inv_correct   : matchesTable q2257Inv_12_AD2 q2257InvTable = true := by decide
theorem q2257_inv_bijective : isBijective6 q2257InvTable = true := by decide
