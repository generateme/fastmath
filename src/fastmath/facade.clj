(ns ^:no-doc fastmath.facade
  "Re-export of functions implemented in internal namespaces.")

(defmacro export
  "Defines a var in the current namespace for each of the qualified symbols `vars`, with the same name, value and documentation. Argument lists are kept with their primitive hints."
  [& vars]
  `(do ~@(for [v vars
               :let [m (select-keys (meta (resolve v)) [:doc :deprecated :arglists])]]
           `(def ~(with-meta (symbol (name v)) (cond-> m (:arglists m) (update :arglists (partial list 'quote)))) ~v))))
