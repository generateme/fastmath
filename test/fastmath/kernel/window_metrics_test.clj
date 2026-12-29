(ns fastmath.kernel.window-metrics-test
  "Spectral metrics of window coefficients: `psl`, `enbw`, `coherent-gain`, `scalloping-loss` against closed forms
  and the table of Harris (1978, periodic windows; the table is rounded to 0.1 dB and 0.01 bin)."
  (:require [clojure.test :refer [deftest is testing]]
            [fastmath.core :as m]
            [fastmath.kernel :as k]))

(defn- periodic [nm opts] (k/window nm 1024 (assoc opts :symmetric? false)))

(deftest closed-forms-test
  (testing "rectangular: enbw 1, coherent gain 1, scalloping loss -20 log10(1 / (N sin(pi / 2N)))"
    (let [w (repeat 16 1.0)]
      (is (m/delta-eq 1.0 (k/enbw w)))
      (is (m/delta-eq 1.0 (k/coherent-gain w)))
      (is (m/delta-eq (- (* 20.0 (m/log10 (/ 1.0 (* 16.0 (m/sin (/ m/PI 32.0)))))))
                      (k/scalloping-loss w)))))
  (testing "periodic Hann: enbw 1.5, coherent gain 0.5 exactly (sums of cosines over full periods vanish)"
    (let [w (periodic :hann nil)]
      (is (m/delta-eq 1.5 (k/enbw w)))
      (is (m/delta-eq 0.5 (k/coherent-gain w)))))
  (testing "the scale of the coefficients does not change enbw, scalloping loss and psl"
    (let [w (periodic :blackman nil)
          w3 (map (fn [x] (* 3.0 x)) w)]
      (is (m/delta-eq (k/enbw w) (k/enbw w3)))
      (is (m/delta-eq (k/scalloping-loss w) (k/scalloping-loss w3)))
      (is (m/delta-eq (k/psl w) (k/psl w3)))))
  (testing "Dolph-Chebyshev achieves its sidelobe level"
    ;; 0.05 dB: the padded DFT samples the equal sidelobes, their tops fall between the samples
    (is (m/delta-eq -50.0 (k/psl (k/window :dolph-chebyshev 1025 {:level -50})) 0.05))))

(def ^:private harris
  ;; window, options, PSL (dB), coherent gain, ENBW (bins), scalloping loss (dB)
  [[:rectangular nil -13.3 1.00 1.00 3.92]
   [:triangular {:shift 0} -26.5 0.50 1.33 1.82]
   [:hann nil -31.5 0.50 1.50 1.42]
   [:hamming nil -42.7 0.54 1.36 1.75]
   [:blackman nil -58.1 0.42 1.73 1.10]
   [:blackman-harris-92db nil -92.0 0.36 2.00 0.83]
   [:kaiser-bessel {:alpha 3} -69.6 0.40 1.80 1.02]])

(deftest harris-test
  (doseq [[nm opts psl cg enbw loss] harris
          :let [w (periodic nm opts)]]
    (testing (str nm)
      ;; the table is rounded: 0.1 dB, 0.01 (gain, bins); Harris prints -13 / -27 / -32 / -43 / -58 / -92 / -69,
      ;; the values here are the measured ones he rounds
      (is (m/delta-eq psl (k/psl w) 0.06))
      (is (m/delta-eq cg (k/coherent-gain w) 0.006))
      (is (m/delta-eq enbw (k/enbw w) 0.006))
      (is (m/delta-eq loss (k/scalloping-loss w) 0.006)))))

(deftest flat-top-test
  (testing "the ripple of the flat main lobe is not the first null"
    (let [p (k/psl (k/window :hft95 1025))]
      (is (m/delta-eq -95.0 p 0.1))))
  (testing "flat-top windows have a scalloping loss near 0"
    (is (< (m/abs (k/scalloping-loss (k/window :hft95 1025))) 0.01))))

(deftest no-sidelobes-test
  (is (nil? (k/psl (k/window :hanning-poisson 1025)))))

(deftest pad-test
  (is (m/delta-eq (k/psl (k/window :hann 65)) (k/psl (k/window :hann 65) {:pad 65536}) 0.01))
  (is (thrown? clojure.lang.ExceptionInfo (k/psl (k/window :hann 65) {:pad 32})))
  (is (thrown? clojure.lang.ExceptionInfo (k/psl (k/window :hann 65) {:pad 100.5}))))

(deftest invalid-input-test
  (doseq [f [k/enbw k/coherent-gain k/scalloping-loss k/psl]]
    (is (thrown? clojure.lang.ExceptionInfo (f [])))
    (is (thrown? clojure.lang.ExceptionInfo (f [1.0 ##NaN])))
    (is (thrown? clojure.lang.ExceptionInfo (f [1.0 -1.0])))
    (is (thrown? clojure.lang.ExceptionInfo (f [1.0 :a]))))
  (is (thrown? clojure.lang.ExceptionInfo (k/psl [1.0]))))
