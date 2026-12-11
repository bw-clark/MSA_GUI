import tkinter as tk
from tkinter import ttk

class FilterRow:
    def __init__(self, parent):

        def on_select(event):
            selected_val = self.box.get()
            if selected_val == 'dihedral':
                self.min_entry.delete(0, tk.END)
                self.min_entry.insert(0, -180)
                self.max_entry.delete(0, tk.END)
                self.max_entry.insert(0, 180)
                self.atom_entry.delete(0, tk.END)
                self.atom_entry.insert(0, 'A1A2A3A4')
            if selected_val == 'distance':
                self.min_entry.delete(0, tk.END)
                self.min_entry.insert(0, 0.0)
                self.max_entry.delete(0, tk.END)
                self.max_entry.insert(0, 1.0)
                self.atom_entry.delete(0, tk.END)
                self.atom_entry.insert(0, 'A1A2')
        self.frame = ttk.Frame(parent)
        # Type selector
        self.kind = tk.StringVar(value="dihedral")
        self.box = ttk.Combobox(self.frame,textvariable=self.kind,values=["distance", "dihedral"],width=10,state="readonly")
        self.box.pack(side="left", padx=5)
        self.box.current(1)
        self.box.bind('<<ComboboxSelected>>', on_select)

        # Atom indices]
        self.atom_entry = ttk.Entry(self.frame, width=20)
        self.atom_entry.insert(0, "A1A2A3A4")

        self.atom_entry.pack(side="left", padx=5)

        # Min / max
        self.min_val = tk.DoubleVar(value=-180.0)
        self.max_val = tk.DoubleVar(value=180.0)
        
        self.min_entry = ttk.Entry(self.frame, textvariable=self.min_val, width=6)
        self.min_entry.pack(side="left")
        ttk.Label(self.frame, text="to").pack(side="left")
        self.max_entry = ttk.Entry(self.frame, textvariable=self.max_val, width=6)
        self.max_entry.pack(side="left")

        # Remove button
        ttk.Button(
            self.frame,
            text="–",
            width=2,
            command=self.frame.destroy
        ).pack(side="left", padx=5)

    def get(self):
        return {
            "type": self.kind.get(),
            "atoms": self.atom_entry.get(),
            "min": self.min_val.get(),
            "max": self.max_val.get()
        }
