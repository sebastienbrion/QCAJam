'use strict';

// Keeps the list of directional expectations in step with the list of
// conditions: one row per condition, default "Present or absent".
module.exports = {

    view_loaded: function(ui) {
        this.updateExpectations(ui);
    },

    view_updated: function(ui) {
        this.updateExpectations(ui);
    },

    conditions_changed: function(ui) {
        this.updateExpectations(ui);
    },

    updateExpectations: function(ui) {

        let conditions = utils.clone(ui.conditions.value(), []);
        let current = utils.clone(ui.dirExp.value(), []);

        let list = [];
        for (let i = 0; i < conditions.length; i++) {
            let found = null;
            for (let j = 0; j < current.length; j++) {
                if (current[j].var === conditions[i]) {
                    found = current[j];
                    break;
                }
            }
            list.push(found === null ? { var: conditions[i], expect: 'both' } : found);
        }

        let value = ui.dirExp.value();
        let oldLength = value === null ? 0 : value.length;
        let changed = oldLength !== list.length || JSON.stringify(value) !== JSON.stringify(list);

        if (changed)
            ui.dirExp.setValue(list);
    }
};
