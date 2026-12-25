-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- BATCH #7 (FINAL WALK-OFF — 7/8 Q_* Inv TCHES 2026(2) TABLE 5 BROKEN!):
--   Q_2256 Inv (TCHES 2026(2) Table 5, Deg 3, bij): 12 AND + 51 XOR + 0 NOT = 63 total, AD=2 ([5,7]), LD=14 (beats BDM 13 AND by -1 AND!)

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

def q2256InvTable : Array Nat := #[0, 1, 2, 3, 4, 7, 5, 6, 8, 16, 32, 58, 9, 19, 61, 37, 10, 17, 50, 43, 11, 18, 45, 54, 41, 52, 63, 34, 47, 48, 56, 39, 12, 29, 62, 49, 53, 57, 31, 13, 20, 27, 55, 36, 51, 33, 23, 25, 59, 42, 24, 21, 26, 22, 60, 44, 30, 14, 40, 38, 35, 46, 15, 28]

def q2256Inv_12_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 3,
  Gate.xor 5 6,
  Gate.xor 1 7,
  Gate.xor 4 6,
  Gate.xor 4 8,
  Gate.xor 0 6,
  Gate.xor 1 10,
  Gate.and 6 7,
  Gate.and 8 6,
  Gate.and 9 10,
  Gate.and 11 5,
  Gate.and 4 12,
  Gate.xor 15 16,
  Gate.xor 4 13,
  Gate.xor 5 19,
  Gate.xor 2 19,
  Gate.xor 0 19,
  Gate.xor 1 20,
  Gate.xor 17 18,
  Gate.xor 3 21,
  Gate.xor 14 25,
  Gate.xor 22 26,
  Gate.xor 7 17,
  Gate.xor 26 28,
  Gate.xor 12 21,
  Gate.xor 24 30,
  Gate.xor 3 15,
  Gate.xor 30 32,
  Gate.xor 14 24,
  Gate.xor 5 34,
  Gate.xor 13 28,
  Gate.xor 11 36,
  Gate.xor 33 37,
  Gate.xor 18 38,
  Gate.and 37 33,
  Gate.and 4 20,
  Gate.and 18 21,
  Gate.and 35 22,
  Gate.and 5 31,
  Gate.and 23 39,
  Gate.and 27 29,
  Gate.xor 27 10,
  Gate.xor 13 17,
  Gate.xor 31 5,
  Gate.xor 29 2,
  Gate.xor 47 40,
  Gate.xor 42 51,
  Gate.xor 45 46,
  Gate.xor 52 53,
  Gate.xor 48 40,
  Gate.xor 42 43,
  Gate.xor 44 56,
  Gate.xor 55 57,
  Gate.xor 45 56,
  Gate.xor 41 50,
  Gate.xor 59 60,
  Gate.xor 8 35,
  Gate.xor 59 62,
  Gate.xor 41 49,
  Gate.xor 57 64,
  Gate.xor 15 29,
  Gate.xor 56 66,
  Gate.xor 65 67
  ],
  outputs := #[54, 58, 65, 61, 63, 68]
}

theorem q2256_inv_acyclic   : isAcyclic q2256Inv_12_AD2 = true := by decide
theorem q2256_inv_and_count : countAnd q2256Inv_12_AD2 = 12 := by decide
theorem q2256_inv_not_count : countNot q2256Inv_12_AD2 = 0 := by decide
theorem q2256_inv_total     : q2256Inv_12_AD2.gates.size = 63 := by decide
theorem q2256_inv_and_depth : andDepth q2256Inv_12_AD2 = 2 := by decide
theorem q2256_inv_correct   : matchesTable q2256Inv_12_AD2 q2256InvTable = true := by decide
theorem q2256_inv_bijective : isBijective6 q2256InvTable = true := by decide
