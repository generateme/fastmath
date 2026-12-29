^:kindly/hide-code
(ns optimization.linear
  (:require [fastmath.optimization :as opt]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization)

;; # Linear programming {.unnumbered}

;; A linear program minimizes or maximizes a linear function of several variables subject to linear equalities and
;; inequalities: production plans, diets, transport, scheduling, assignments. `linear-optimization` solves it with the
;; simplex method of Apache Commons Math. This page covers:
;;
;; * **Linear optimization**: the target, the two forms of constraints, the options and the feasible region of a
;;   problem in two variables.
;; * **Infeasible and unbounded problems**: what is thrown.
;; * A **Comparison** of the pivot rules on the Klee-Minty cubes, and **Use cases**: the cheapest diet and a sudoku.

(require '[fastmath.optimization :as opt])

;; ## Linear optimization

(book/defined-functions "Linear optimization" '[linear-optimization])

;; The problem: find $x = (x_1, \dots, x_n)$ which minimizes (or maximizes) the target
;;
;; $$f(x) = a_1 x_1 + \dots + a_n x_n + c$$
;;
;; subject to constraints, each of the form
;;
;; $$b_1 x_1 + \dots + b_n x_n \;R\; d$$
;;
;; where $R$ is $\le$, $\ge$ or $=$. The constraints cut out a convex polygon (a polytope in more dimensions), the
;; feasible region. The optimum lies at one of its vertices; the simplex method walks from vertex to vertex while the
;; target improves.
;;
;; The calls:
;;
;; * `(linear-optimization target constraints)` returns `[point value]`, the minimum,
;; * `(linear-optimization target constraints options)` returns `[point value]`, or a map with `:stats? true`.
;;
;; The target is the vector `[a1 ... an c]`, the constant last. The constraints are one flat sequence of triplets
;; `left R right`:
;;
;; * `[b1 ... bk] R d` - the left side has coefficients only, `d` is a number,
;; * `[b1 ... bk c1] R [e1 ... el c2]` - both sides are linear functions with their constants last.
;;
;; A side may have fewer coefficients than the target has variables, the missing ones are zeros.

(book/parameters [{:name "`target`" :meaning "the target function" :values "`[a1 ... an c]`, at least one coefficient and the constant"}
                  {:name "`constraints`" :meaning "the constraints" :values "a flat sequence of triplets `left R right`, a multiple of 3 elements; at most $n$ coefficients on a side"}
                  {:name "`R`" :meaning "the relation" :values "`<=` (also `:<=`, `:leq`), `>=` (also `:>=`, `:geq`), `=` (also `:=`, `:eq`), symbols or keywords"}
                  {:name "`:goal`" :meaning "minimum or maximum" :values "`:minimize` (default) - the smallest value, `:maximize` - the largest value"}
                  {:name "`:non-negative?`" :meaning "restrict every variable to $x_i \\ge 0$" :values "`false` (default) - free variables, `true` - non-negative variables"}
                  {:name "`:rule`" :meaning "the pivot rule: which variable enters the basis" :values "`:dantzig` (default) - the largest improvement of the target, `:bland` - the smallest index, never cycles"}
                  {:name "`:max-iters`" :meaning "the limit of iterations" :values "integer, default 10000; exceeding it throws"}
                  {:name "`:epsilon`" :meaning "the tolerance of the optimality test" :values "default `1e-6`"}
                  {:name "`:max-ulps`" :meaning "the tolerance of the comparison of doubles, in units of the last place" :values "default 10"}
                  {:name "`:cut-off`" :meaning "pivot elements smaller than this are zeros" :values "default `1e-10`"}
                  {:name "`:stats?`" :meaning "the form of the result" :values "`false` - `[point value]` (default), `true` - a map with `:point`, `:value`, `:iterations` and `:evaluations` (always 0)"}])

;; The running example: maximize $3x + 2y$ subject to
;;
;; * $x + y \le 4$,
;; * $x + 3y \le 6$,
;; * $x \le 3$,
;; * $x \ge 0$ and $y \ge 0$.

(def target [3 2 0])

(def constraints [[1 1] :<= 4
                  [1 3] :<= 6
                  [1 0] :<= 3])

(def optimum (opt/linear-optimization target constraints {:goal :maximize :non-negative? true}))

optimum

;; The feasible region is shaded, the dashed lines are the levels $3x + 2y = v$; the optimum is the vertex on the
;; highest level which touches the region. The half-planes are written as $a x + b y \le c$:

(def half-planes [["x + y ≤ 4" [1 1 4]] ["x + 3y ≤ 6" [1 3 6]] ["x ≤ 3" [1 0 3]] ["x ≥ 0" [-1 0 0]] ["y ≥ 0" [0 -1 0]]])

(charts/feasible-region half-planes {:domain {:x [-0.5 5.0] :y [-0.5 3.0]} :objective [3 2] :levels [3 7 (second optimum)]
                                     :points [(first optimum)] :x "$x$" :y "$y$"
                                     :title "Feasible region, levels of 3x + 2y and the maximum"})

(book/examples
 (opt/linear-optimization target constraints {:goal :maximize :non-negative? true})
 (opt/linear-optimization [3 2 0] '[[1 1] <= 4 [1 3] <= 6 [1 0] <= 3 [1 0] >= 0 [0 1] >= 0] {:goal :maximize})
 (opt/linear-optimization [3 2 0] [[1 1] :leq 4 [1 3] :leq 6 [1] :leq 3] {:goal :maximize :non-negative? true})
 (opt/linear-optimization [3 2 10] constraints {:goal :maximize :non-negative? true})
 (opt/linear-optimization [3 2 0] [[1 0 0] :<= [0 -1 4] [1 3] :<= 6 [1 0] :<= 3] {:goal :maximize :non-negative? true})
 (opt/linear-optimization [3 2 0] [[1 1] := 4 [1 3] :<= 6] {:non-negative? true})
 (opt/linear-optimization target constraints {:goal :maximize :non-negative? true :rule :bland})
 (opt/linear-optimization target constraints {:goal :maximize :non-negative? true :epsilon 1.0e-9 :max-ulps 5 :cut-off 1.0e-12}))

;; The second form puts a linear function on both sides. $x \le 4 - y$ is the first constraint again:

(opt/linear-optimization [3 2 0] [[1 0 0] :<= [0 -1 4] [1 3] :<= 6 [1 0] :<= 3] {:goal :maximize :non-negative? true})

;; Without `:non-negative?` the variables are free. The minimum of the same target stops at the lower bounds $-1$
;; written as constraints; with `:non-negative?` the bounds $x, y \ge 0$ apply as well:

(opt/linear-optimization [3 2 0] [[1 1] :<= 4 [1 3] :<= 6 [1 0] :<= 3 [1 0] :>= -1 [0 1] :>= -1])

(opt/linear-optimization [3 2 0] [[1 1] :<= 4 [1 3] :<= 6 [1 0] :<= 3 [1 0] :>= -1 [0 1] :>= -1] {:non-negative? true})

;; The statistics:

(opt/linear-optimization target constraints {:goal :maximize :non-negative? true :stats? true})

;; A limit of iterations too small throws:

(try (opt/linear-optimization target constraints {:goal :maximize :non-negative? true :max-iters 1})
     (catch Exception e (ex-message e)))

;; A constraint with more coefficients than the target has variables throws `ex-info`:

(try (opt/linear-optimization [3 2 0] [[1 1 1] :<= 4] {:goal :maximize :non-negative? true})
     (catch Exception e (ex-data e)))

;; So does an unknown relation, a sequence which isn't made of triplets, and a target without coefficients:

(try (opt/linear-optimization target [[1 1] :< 4]) (catch Exception e (ex-data e)))

(try (opt/linear-optimization target [[1 1] :<= 4 [1 3]]) (catch Exception e (ex-data e)))

(try (opt/linear-optimization [5] [[1] :<= 4]) (catch Exception e (ex-data e)))

;; ## Infeasible and unbounded problems

(book/possible-issue
 "no solution"
 "An empty feasible region and a target which improves without end have no optimum. Both throw the exceptions of Apache Commons Math, not `ex-info`."
 "Infeasible: $x + y \\le 1$ and $x + y \\ge 3$ with $x, y \\ge 0$."
 (try (opt/linear-optimization [1 1 0] [[1 1] :<= 1 [1 1] :>= 3] {:non-negative? true})
      (catch Exception e [(type e) (ex-message e)]))
 "Unbounded: maximize $x + y$ with $x - y \\le 1$ and $x, y \\ge 0$."
 (try (opt/linear-optimization [1 1 0] [[1 -1] :<= 1] {:goal :maximize :non-negative? true})
      (catch Exception e [(type e) (ex-message e)]))
 (charts/arrange [(charts/feasible-region [["x + y ≤ 1" [1 1 1]] ["x + y ≥ 3" [-1 -1 -3]] ["x ≥ 0" [-1 0 0]] ["y ≥ 0" [0 -1 0]]]
                                          {:domain {:x [-0.5 4.0] :y [-0.5 4.0]} :x "$x$" :y "$y$" :title "Infeasible: no region"})
                  (charts/feasible-region [["x - y ≤ 1" [1 -1 1]] ["x ≥ 0" [-1 0 0]] ["y ≥ 0" [0 -1 0]]]
                                          {:domain {:x [-0.5 4.0] :y [-0.5 4.0]} :objective [1 1] :levels [2 4 6]
                                           :x "$x$" :y "$y$" :title "Unbounded: the levels of x + y grow without end"})]
                 {:height 420})
 "Catch both, or check the problem: every variable bounded by the constraints in the direction of the goal.")

;; ## Comparison

;; The Klee-Minty cube of dimension $n$ makes the Dantzig rule visit all $2^n$ vertices: maximize
;;
;; $$\sum_{j=1}^{n} 2^{n-j} x_j$$
;;
;; subject to, for $i = 1, \dots, n$,
;;
;; $$\sum_{j=1}^{i-1} 2^{i-j+1} x_j + x_i \le 5^i$$
;;
;; and $x \ge 0$. The maximum is $5^n$ at $x = (0, \dots, 0, 5^n)$.

(defn klee-minty [n]
  [(conj (mapv (fn [j] (m/pow 2.0 (- n j))) (range 1 (inc n))) 0.0)
   (mapcat (fn [i] [(conj (mapv (fn [j] (m/pow 2.0 (+ (- i j) 1))) (range 1 i)) 1.0) :<= (m/pow 5.0 i)])
           (range 1 (inc n)))])

(def klee-minty-runs
  (for [rule [:dantzig :bland] n (range 2 9)]
    (let [[target constraints] (klee-minty n)
          {:keys [value iterations]} (opt/linear-optimization target constraints {:goal :maximize :non-negative? true
                                                                                   :rule rule :stats? true})]
      {:rule rule :n n :iterations iterations :error (m/abs (- (/ value (m/pow 5.0 n)) 1.0))})))

(charts/series (for [rule [:dantzig :bland]]
                 [(name rule) (for [{:keys [n iterations] :as run} klee-minty-runs :when (= rule (:rule run))] [n iterations])])
               {:log-y? true :x "dimension $n$" :y "iterations" :title "Iterations on the Klee-Minty cubes"})

;; Dantzig's rule takes $2^n - 1$ iterations, Bland's rule far fewer here. Both find the maximum exactly; the largest
;; relative error over all runs:

(apply max (map :error klee-minty-runs))

;; ## Use cases

;; #### The cheapest diet

;; Choose daily amounts of foods with the smallest cost which give enough energy, protein and calcium.
;;
;; 1. Write the foods: cost and nutrients per portion.
;; 2. Write the requirements as constraints, one per nutrient, the amounts limited per food.
;; 3. Minimize the cost with non-negative amounts.
;; 4. Check which requirements are tight.

;; Cost (per portion), energy (kcal), protein (g) and calcium (mg) of six foods:

(def foods
  [{:food "oatmeal" :cost 0.30 :energy 110 :protein 4 :calcium 2}
   {:food "chicken" :cost 2.40 :energy 205 :protein 32 :calcium 12}
   {:food "eggs" :cost 1.30 :energy 160 :protein 13 :calcium 54}
   {:food "milk" :cost 0.90 :energy 160 :protein 8 :calcium 285}
   {:food "cherry pie" :cost 2.00 :energy 420 :protein 4 :calcium 22}
   {:food "pork and beans" :cost 1.90 :energy 260 :protein 14 :calcium 80}])

(book/table ["food" "cost" "energy" "protein" "calcium"] (map (juxt :food :cost :energy :protein :calcium) foods))

;; At least 2000 kcal, 55 g of protein and 800 mg of calcium, at most four portions of each food:

(def requirements {:energy 2000 :protein 55 :calcium 800})

(def diet-constraints
  (concat (mapcat (fn [[nutrient amount]] [(mapv nutrient foods) :>= amount]) requirements)
          (mapcat (fn [i] [(assoc (vec (repeat (count foods) 0)) i 1) :<= 4]) (range (count foods)))))

(def diet (opt/linear-optimization (conj (mapv :cost foods) 0) diet-constraints {:non-negative? true}))

;; The portions and the cost of a day:

[(zipmap (map :food foods) (first diet)) (second diet)]

;; The nutrients of the diet against the requirements: energy and protein are tight, calcium has a surplus.

(for [[nutrient amount] requirements]
  [nutrient (reduce + (map (fn [food x] (* (nutrient food) x)) foods (first diet))) amount])

;; #### Sudoku

;; A sudoku is a linear program in 729 variables $x_{v,r,c} \in [0, 1]$: $x_{v,r,c} = 1$ when the cell in row $r$ and
;; column $c$ holds the value $v + 1$. Every constraint is an equality with the right side 1, and the target is 0, so
;; any feasible point is a solution.
;;
;; 1. Number the variables: $81v + 9r + c$ for $v, r, c$ from 0 to 8.
;; 2. Write the constraints: each cell holds one value, each value appears once in every row, every column and every
;;    box, and the given cells are fixed.
;; 3. Solve with non-negative variables and a limit of iterations above the default.
;; 4. Check that the solution is integral: the linear program has no integer constraints, so a fractional vertex is
;;    possible.
;; 5. Read the grid.

;; The puzzle, rows top to bottom, 0 for an empty cell:

(def puzzle
  [[0 0 8 0 4 2 0 0 3]
   [0 6 0 0 0 0 0 1 0]
   [0 3 0 0 0 7 0 0 0]
   [0 0 0 0 0 5 3 0 0]
   [0 4 0 9 0 1 0 7 0]
   [0 0 5 2 0 0 0 0 0]
   [0 0 0 3 0 0 0 4 0]
   [0 5 0 0 0 0 0 6 0]
   [7 0 0 6 1 0 9 0 0]])

(book/table (map str (range 1 10)) (map (fn [row] (map (fn [v] (if (zero? v) "" v)) row)) puzzle)
            {:widths (repeat 9 1)})

;; The variable index and a constraint, the sum of the given variables equal to 1:

(defn variable [v r c] (+ (* 81 v) (* 9 r) c))

(defn exactly-one [indices]
  [(reduce (fn [row i] (assoc row i 1)) (vec (repeat 729 0)) indices) := 1])

(def sudoku-constraints
  (concat
   (mapcat exactly-one (for [r (range 9) c (range 9)] (for [v (range 9)] (variable v r c))))
   (mapcat exactly-one (for [v (range 9) r (range 9)] (for [c (range 9)] (variable v r c))))
   (mapcat exactly-one (for [v (range 9) c (range 9)] (for [r (range 9)] (variable v r c))))
   (mapcat exactly-one (for [v (range 9) br (range 3) bc (range 3)]
                         (for [r (range (* 3 br) (* 3 (inc br))) c (range (* 3 bc) (* 3 (inc bc)))] (variable v r c))))
   (mapcat exactly-one (for [r (range 9) c (range 9) :let [v (get-in puzzle [r c])] :when (pos? v)]
                         [(variable (dec v) r c)]))))

;; The number of constraints:

(/ (count sudoku-constraints) 3)

(def sudoku (opt/linear-optimization (conj (vec (repeat 729 0)) 0) sudoku-constraints
                                     {:non-negative? true :max-iters 100000 :stats? true}))

;; The iterations, and the largest distance of a variable from an integer:

[(:iterations sudoku) (apply max (map (fn [x] (m/abs (- x (m/round x)))) (:point sudoku)))]

;; The solved grid:

(def solution
  (let [point (:point sudoku)]
    (for [r (range 9)]
      (for [c (range 9)]
        (inc (first (filter (fn [v] (> (point (variable v r c)) 0.5)) (range 9))))))))

(book/table (map str (range 1 10)) solution {:widths (repeat 9 1)})

;; Every row, column and box holds the values 1 to 9:

(let [complete? (fn [cells] (= (set cells) (set (range 1 10))))
      rows (vec (map vec solution))]
  (and (every? complete? rows)
       (every? complete? (apply map vector rows))
       (every? complete? (for [br (range 3) bc (range 3)]
                           (for [r (range (* 3 br) (* 3 (inc br))) c (range (* 3 bc) (* 3 (inc bc)))] (get-in rows [r c]))))))

;; ## Reference

(reference/reference)
