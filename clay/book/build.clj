(ns book.build
  "Builds the fastmath book (Clay + Quarto) from `clay/` into `docs/clay` (wiped first).
  Settings live in `clay.edn`, the chapter order in `chapters.edn` of its `:base-source-path` (`clay/`).

  CLI: `clojure -T:build clay` or `clojure -M:clay` (build), `clojure -M:clay serve [port]` (build, then Clay serves
  `docs/clay` until stopped, default http://localhost:1971/), `chapter <file-or-part> ...` after either (only these
  chapters: paths from `chapters.edn` or part titles, e.g. `clojure -M:clay serve 1972 chapter polynomials.clj
  Interpolation`; `docs/clay` then holds those chapters only, in the book's order). REPL (with the `:clay` alias):
  `(make-book!)`, `(make-book! {:show true})`, `(make-book! {:source-path [\"polynomials.clj\"]})`."
  (:require [clojure.edn :as edn]
            [clojure.java.io :as io]
            [scicloj.clay.v2.api :as clay]))

(defn chapters
  "Book chapters from `chapters.edn` in Clay's `:base-source-path` (`clay.edn`), in reading order: notebook paths
  relative to it and `{:part title :chapters [path ...]}` parts (one level, Quarto's limit); parts without chapters are
  left out."
  []
  (into [] (remove #(and (map? %) (empty? (:chapters %))))
        (edn/read-string (slurp (io/file (:base-source-path (clay/config)) "chapters.edn")))))

(defn chapter-paths
  "Notebook paths of `chapters` (as [[chapters]] returns them) in reading order, parts flattened."
  [chapters]
  (vec (mapcat #(if (map? %) (:chapters %) [%]) chapters)))

(defn- select-chapters
  "The chapters named by `names` (notebook paths or part titles) in the shape of [[chapters]], in the book's order: a
  named part whole, a named path of a part inside its part."
  [chapters names]
  (let [named (set names)]
    (vec (keep (fn [entry]
                 (if (map? entry)
                   (if (named (:part entry))
                     entry
                     (when-let [paths (seq (filter named (:chapters entry)))]
                       (assoc entry :chapters (vec paths))))
                   (when (named entry) entry)))
               chapters))))

(defn- unknown-names
  "The `names` that are neither a notebook path nor a part title of `chapters`."
  [chapters names]
  (let [known (into (set (chapter-paths chapters)) (keep :part chapters))]
    (vec (remove known names))))

(defn make-book!
  "Render the book with Clay; `options` are merged over the defaults (no browser, no server; `{:show true}` starts
  Clay's server on `docs/clay`, `:port` chooses its port).
  Returns Clay's summary."
  ([] (make-book! {}))
  ([options]
   (clay/make! (merge {:source-path (chapters)
                       :format [:quarto :html]
                       :book {:favicon "clay/resources/favicon.png"
                              :title "Fastmath documentation"
                              ;; parts collapsed, Quarto expands the part of the current page
                              :sidebar {:collapse-level 1}}
                       :show false
                       :browse false}
                      options))))

(defn- port-free?
  "Can a server bind `port` now?"
  [port]
  (try (with-open [_ (java.net.ServerSocket. (int port))] true)
       (catch java.io.IOException _ false)))

(defn- parse-args
  "`{:serve :port :chapters}` of the CLI `args`: `[serve [port]] [chapter <file-or-part> ...]` - none (build only),
  `serve` (build, then serve with Clay; `:port` nil - Clay picks the first free port from 1971), `chapter` with one or
  more notebook paths or part titles (only these, in the book's order).
  Throws `ex-info` for anything else."
  [args]
  (let [usage "Usage: clojure -M:clay [serve [port]] [chapter <file-or-part> ...]"
        fail! (fn [message data] (throw (ex-info (str message " " usage) data)))
        [serve-args chapter-args] (split-with (complement #{"chapter"}) args)
        [command port & more] serve-args
        port-number (when port (parse-long port))
        names (vec (rest chapter-args))]
    (when (and (seq chapter-args) (empty? names))
      (fail! (str "Unknown arguments " (pr-str chapter-args) ".") {:key :args :value args}))
    (when (and (seq serve-args) (or (not= "serve" command) (seq more)))
      (fail! (str "Unknown arguments " (pr-str serve-args) ".") {:key :args :value args}))
    (when (and port (not (and port-number (<= 1 port-number 65535))))
      (fail! (str "Port should be a number 1-65535, got " (pr-str port) ".") {:key :port :value port}))
    (cond-> {:serve (= "serve" command)}
      port-number (assoc :port port-number)
      (seq names) (assoc :chapters names))))

(defn- exit!
  [code message]
  (shutdown-agents)
  (when message (binding [*out* *err*] (println message)))
  (System/exit code))

(defn -main
  "Build the book; with `serve [port]` keep Clay's server running on `docs/clay` until stopped (Ctrl-C)."
  [& args]
  (let [{:keys [serve port] names :chapters} (try (parse-args args)
                                           (catch clojure.lang.ExceptionInfo e (exit! 1 (ex-message e))))
        _ (when (and port (not (port-free? port))) ;; fail before the build wipes docs/clay
            (exit! 1 (str "Port " port " is in use.")))
        all-chapters (chapters)
        unknown (unknown-names all-chapters names)
        _ (when (seq unknown)
            (exit! 1 (str "Unknown chapter(s) " (pr-str unknown) ", expected paths or part titles of "
                          (pr-str all-chapters) ".")))
        selected (if names (select-chapters all-chapters names) all-chapters)
        paths (chapter-paths selected)
        ;; Clay rethrows when Quarto fails (e.g. on a notebook that failed to evaluate); its output above names the cause
        {:keys [info]} (try (make-book! (cond-> {:source-path selected}
                                          serve (assoc :show true)
                                          port (assoc :port port)))
                            (catch Exception e (exit! 1 (str "Clay failed: " (ex-message e)
                                                             ", see the Clay output above."))))
        ;; Clay (checked with 2.0.24) reports a failing notebook of a multi-chapter book only by printing it: `:info`
        ;; starts with one entry per chapter, nil for a failed one (a single-chapter book rethrows instead)
        failed (keep-indexed (fn [i v] (when (nil? v) (nth paths i))) (take (count paths) info))]
    (cond
      (seq failed) (exit! 1 (str (count failed) " notebook(s) failed: " (pr-str (vec failed))
                                 ", see the Clay output above."))
      (not serve) (exit! 0 nil)
      :else (println "Serving the book (Ctrl-C to stop)."))))
