(ns ^:no-doc fastmath.facade
  "Re-export of functions implemented in internal namespaces.")

(defmacro export
  "Defines a var in the current namespace for each of the qualified symbols `vars`, with the same name, value and documentation. Argument lists are kept with their primitive hints, the source location is that of the implementation."
  [& vars]
  `(do ~@(mapcat (fn [v]
                   (let [exported (symbol (name v))
                         {:keys [arglists] :as m} (select-keys (meta (resolve v)) [:doc :deprecated :arglists])]
                     [`(def ~(with-meta exported (cond-> m arglists (assoc :arglists (list 'quote arglists)))) ~v)
                      ;; `def` always sets its own location
                      `(alter-meta! (var ~exported) merge (select-keys (meta (var ~v)) [:file :line :column]))]))
                 vars)))
