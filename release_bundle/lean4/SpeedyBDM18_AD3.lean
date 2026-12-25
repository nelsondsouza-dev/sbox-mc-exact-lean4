-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- BATCH #4 (CLEAN): APPLES-TO-APPLES SPEEDY_BDM (TCHES 2026(2) Table 5 / L254 transposed LUT, L=28, bij):
--   18 AND + 67 XOR + 1 XNOR + 0 NOT = 86 total, AD=3 ([7,7,4]), LD=18
--   Strictly beats BDM TCHES 2026(2) Table 5 (20 AND, AD=3) by -2 ANDs on BDM's exact transposed LUT!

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

def speedyBdmTable : Array Nat := #[8, 0, 9, 3, 56, 16, 41, 19, 12, 13, 4, 7, 48, 1, 32, 35, 26, 18, 24, 50, 62, 22, 44, 54, 28, 29, 20, 55, 52, 5, 36, 39, 2, 6, 11, 15, 51, 23, 33, 21, 10, 27, 31, 14, 49, 17, 37, 53, 34, 38, 42, 46, 58, 30, 40, 60, 43, 59, 47, 63, 57, 25, 45, 61]

def speedyBdm_18_AD3 : Circuit6 := {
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
  Gate.xor 8 9,
  Gate.xor 2 15,
  Gate.and 6 7,
  Gate.and 8 4,
  Gate.and 16 9,
  Gate.and 5 6,
  Gate.and 10 11,
  Gate.and 12 1,
  Gate.and 13 14,
  Gate.xor 18 23,
  Gate.xor 5 19,
  Gate.xor 2 25,
  Gate.xor 18 21,
  Gate.xor 12 17,
  Gate.xor 5 22,
  Gate.xor 28 29,
  Gate.xor 0 2,
  Gate.xor 21 31,
  Gate.xor 22 23,
  Gate.xor 9 33,
  Gate.xor 14 20,
  Gate.xor 5 35,
  Gate.xor 18 29,
  Gate.xor 26 37,
  Gate.and 24 25,
  Gate.and 22 36,
  Gate.and 32 30,
  Gate.and 5 34,
  Gate.and 38 5,
  Gate.and 26 27,
  Gate.and 12 28,
  Gate.xor 23 40,
  Gate.xor 20 43,
  Gate.xor 24 46,
  Gate.xor 3 48,
  Gate.xor 28 32,
  Gate.xor 36 50,
  Gate.xor 7 35,
  Gate.xor 34 52,
  Gate.xor 47 53,
  Gate.xor 41 43,
  Gate.xor 53 55,
  Gate.xor 50 56,
  Gate.xor 28 45,
  Gate.xor 43 58,
  Gate.xor 2 59,
  Gate.xor 23 27,
  Gate.xor 39 61,
  Gate.xor 42 62,
  Gate.and 57 63,
  Gate.and 49 46,
  Gate.and 47 54,
  Gate.and 51 60,
  Gate.xor 33 42,
  Gate.xor 19 55,
  Gate.xor 18 69,
  Gate.xor 67 70,
  Gate.xor 57 9,
  Gate.xor 72 18,
  Gate.xor 38 35,
  Gate.xor 2 68,
  Gate.xor 74 75,
  Gate.xor 54 76,
  Gate.xor 73 39,
  Gate.xor 52 23,
  Gate.xor 67 79,
  Gate.xor 66 80,
  Gate.xor 44 81,
  Gate.xor 25 21,
  Gate.xor 43 83,
  Gate.xor 40 44,
  Gate.xor 84 85,
  Gate.xor 78 43,
  Gate.xor 65 66,
  Gate.xor 87 88,
  Gate.xor 64 89,
  Gate.xnor 59 68
  ],
  outputs := #[82, 86, 77, 91, 71, 90]
}

theorem speedy_bdm_acyclic   : isAcyclic speedyBdm_18_AD3 = true := by decide
theorem speedy_bdm_and_count : countAnd speedyBdm_18_AD3 = 18 := by decide
theorem speedy_bdm_not_count : countNot speedyBdm_18_AD3 = 0 := by decide
theorem speedy_bdm_total     : speedyBdm_18_AD3.gates.size = 86 := by decide
theorem speedy_bdm_and_depth : andDepth speedyBdm_18_AD3 = 3 := by decide
theorem speedy_bdm_correct   : matchesTable speedyBdm_18_AD3 speedyBdmTable = true := by decide
theorem speedy_bdm_bijective : isBijective6 speedyBdmTable = true := by decide
